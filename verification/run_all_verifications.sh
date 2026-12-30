#!/usr/bin/env bash
set -euo pipefail

# One-command reproducible verification suite.
# Compiles C++20 verifiers into an ephemeral temporary directory so zero
# compiled binaries are ever left inside the repository tree.

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"
TMP_BUILD="$(mktemp -d)"
trap 'rm -rf "${TMP_BUILD}"' EXIT

CXX="${CXX:-clang++}"
PYTHON="${PYTHON:-python3}"

echo "=== 1. Compiling C++20 verifiers in ephemeral build directory ==="
"${CXX}" -std=c++20 -O3 -Wall -Wextra -pedantic \
    "${SCRIPT_DIR}/verify_l21_exhaustive.cpp" -o "${TMP_BUILD}/verify_l21_exhaustive"
"${CXX}" -std=c++20 -O3 -Wall -Wextra -pedantic \
    "${SCRIPT_DIR}/verify_doubled_squares.cpp" -o "${TMP_BUILD}/verify_doubled_squares"

echo "=== 2. C++20 exhaustive O(|V|^2) verification of primary L(2,1) witnesses ==="
"${TMP_BUILD}/verify_l21_exhaustive" "${REPO_ROOT}/witnesses/witness_Q15_S25.txt" --full-n2
"${TMP_BUILD}/verify_l21_exhaustive" "${REPO_ROOT}/witnesses/witness_Q16_S27.txt" --full-n2
"${TMP_BUILD}/verify_l21_exhaustive" "${REPO_ROOT}/witnesses/witness_Q15_S27.txt" --full-n2

echo "=== 3. C++20 verification of companion square-coloring witnesses ==="
"${TMP_BUILD}/verify_l21_exhaustive" "${REPO_ROOT}/witnesses/witness_Q8_sq_13col.txt"
"${TMP_BUILD}/verify_l21_exhaustive" "${REPO_ROOT}/witnesses/witness_Q8_sq_14col.txt"
"${TMP_BUILD}/verify_l21_exhaustive" "${REPO_ROOT}/witnesses/witness_Q9_sq_14col.txt"

echo "=== 4. C++20 hostile negative controls (16 mutations) ==="
"${TMP_BUILD}/verify_l21_exhaustive" --negative-controls "${REPO_ROOT}/witnesses"

echo "=== 5. C++20 verification of doubled k=5 components (Q_17^2, Q_18^2, Q_19^2, Q_15 BIPODD) ==="
"${TMP_BUILD}/verify_doubled_squares" "${REPO_ROOT}/witnesses"

echo "=== 6. Deterministic constructor & infinite-family check ==="
"${PYTHON}" -B "${SCRIPT_DIR}/construct_witnesses.py" --witnesses-dir "${REPO_ROOT}/witnesses"

echo "=== 7. Independent zero-shared-code Python ball-checker ==="
"${PYTHON}" -B "${SCRIPT_DIR}/independent_verify.py" --witnesses-dir "${REPO_ROOT}/witnesses"

if [[ -f "${REPO_ROOT}/SHA256SUMS" ]]; then
    echo "=== 8. SHA-256 manifest integrity check ==="
    (cd "${REPO_ROOT}" && shasum -a 256 -c SHA256SUMS)
fi

echo "=== ALL VERIFICATION CHECKS PASSED ==="
