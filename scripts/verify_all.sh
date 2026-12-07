#!/usr/bin/env bash
set -euo pipefail

# Independent end-to-end verification suite for bh-radar.

SKIP_INSTALL=0
for arg in "$@"; do
    case "$arg" in
        --skip-install) SKIP_INSTALL=1 ;;
        -h|--help)
            echo "Usage: $(basename "$0") [--skip-install]"
            exit 0
            ;;
        *) echo "Unknown option: $arg" >&2; exit 2 ;;
    esac
done

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"
PY="${PYTHON:-$(command -v python3 || command -v python || true)}"
FRESH_PREFIX="${FRESH_PREFIX:-${TMPDIR:-/tmp}/bh_radar_fresh_install}"
REPORT_DIR="${ROOT_DIR}/verification/reports"

rm -rf "${FRESH_PREFIX}"
mkdir -p "${REPORT_DIR}"

echo "=== [1/5] Toolchain & Environment Check ==="
rustc --version
cargo --version
echo "ROOT_DIR=${ROOT_DIR}"
echo "CARGO_TARGET_DIR=${CARGO_TARGET_DIR:-${ROOT_DIR}/target}"

echo "=== [2/5] Format, Clippy, Docs, Unit Tests & Release Build ==="
cd "${ROOT_DIR}"
cargo fmt --all --check
cargo clippy --workspace --all-targets -- -D warnings
cargo doc --workspace --no-deps
cargo test --workspace
cargo build --release -p bh-cli

TARGET_DIR="${CARGO_TARGET_DIR:-${ROOT_DIR}/target}"
BIN="${TARGET_DIR}/release/bh-radar"
if [[ ! -x "${BIN}" && -x "${TARGET_DIR}/release/bh-radar.exe" ]]; then
    BIN="${TARGET_DIR}/release/bh-radar.exe"
fi
if [[ ! -x "${BIN}" ]]; then
    echo "FAIL: Missing standalone binary at ${BIN}" >&2
    exit 1
fi

echo "=== [3/5] Shared-Library Audit & Offline CLI Self-Test ==="
FORBIDDEN_LIBS='cfitsio|heasoft|xspec|glog|pil|lapack|gfortran|openssl|libssl|libcrypto'
if command -v ldd >/dev/null 2>&1; then
    LDD_OUT="$(ldd "${BIN}" 2>&1 || true)"
    echo "${LDD_OUT}"
    if echo "${LDD_OUT}" | grep -qiE "${FORBIDDEN_LIBS}"; then
        echo "FAIL: bh-radar binary links forbidden external C/Fortran/OpenSSL libraries!" >&2
        exit 1
    fi
elif command -v otool >/dev/null 2>&1; then
    OTOOL_OUT="$(otool -L "${BIN}" 2>&1 || true)"
    echo "${OTOOL_OUT}"
    if echo "${OTOOL_OUT}" | grep -qiE "${FORBIDDEN_LIBS}"; then
        echo "FAIL: bh-radar binary links forbidden external C/Fortran/OpenSSL libraries!" >&2
        exit 1
    fi
else
    echo "Skipping POSIX shared-library audit (neither ldd nor otool found)."
fi

"${BIN}" --help >/dev/null
for sub in analyze catalog-run catalog self-test sxt-benchmark; do
    "${BIN}" "${sub}" --help >/dev/null
done
"${BIN}" self-test
"${BIN}" sxt-benchmark --output "${REPORT_DIR}/sxt_benchmark.json"

echo "=== [4/5] Zero-Patch Install Smoke Check ==="
if [[ "${SKIP_INSTALL}" -eq 0 ]]; then
    PREFIX="${FRESH_PREFIX}" bash "${ROOT_DIR}/scripts/install.sh" --prefix "${FRESH_PREFIX}"
else
    echo "SKIPPED (--skip-install)"
fi

echo "=== [5/5] Independent Python/SciPy Verification ==="
if [[ -n "${PY}" ]] && "${PY}" -c "import numpy, scipy" >/dev/null 2>&1; then
    if [[ -n "${BH_RADAR_RESULTS_DIR:-}" && -d "${BH_RADAR_RESULTS_DIR}" ]]; then
        "${PY}" "${ROOT_DIR}/verification/verify_bh_independent.py" \
            --results-dir "${BH_RADAR_RESULTS_DIR}" \
            --output "${REPORT_DIR}/bh_verification_audit.json"
    else
        "${PY}" "${ROOT_DIR}/verification/verify_bh_independent.py" \
            --math-only \
            --output "${REPORT_DIR}/bh_math_audit.json"
    fi
else
    echo "SKIPPED independent Python/SciPy audit (python3/numpy/scipy not available)."
fi

echo "ALL BH-RADAR VERIFICATION CHECKS PASSED!"
