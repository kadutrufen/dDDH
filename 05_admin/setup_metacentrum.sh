#!/usr/bin/env bash
set -euo pipefail

# setup_metacentrum.sh — Provision the identical `dddh` runtime environment,
# build and install `dddh-core` into $CONDA_PREFIX/bin, and verify via run_tests.sh.
# Strictly uses relative paths from repository root (no hardcoded user paths).

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
ENV_YAML="${REPO_ROOT}/05_admin/environment.yml"
RUST_DIR="${REPO_ROOT}/02_scripts/core_rust"
ENV_NAME="${DDDH_ENV_NAME:-dddh}"

# Optional MetaCentrum module hooks (no-op if `module` command is absent)
if command -v module >/dev/null 2>&1; then
  for module_name in mambaforge miniforge3 conda rust; do
    module add "${module_name}" >/dev/null 2>&1 || true
  done
fi

SOLVER_BIN=""
if command -v mamba >/dev/null 2>&1; then
  SOLVER_BIN="mamba"
elif command -v conda >/dev/null 2>&1; then
  SOLVER_BIN="conda"
else
  echo "ERROR: Neither mamba nor conda found on PATH." >&2
  exit 1
fi

if ! command -v cargo >/dev/null 2>&1; then
  if [[ -x "${HOME}/.cargo/bin/cargo" ]]; then
    export PATH="${HOME}/.cargo/bin:${PATH}"
  else
    echo "ERROR: Rust 'cargo' toolchain not found on PATH or \$HOME/.cargo/bin (load rust module or install rustup)." >&2
    exit 1
  fi
fi

SSL_ARGS=()
if [[ "${SOLVER_BIN}" == "mamba" && -n "${SSL_CERT_FILE:-}" && -r "${SSL_CERT_FILE}" ]]; then
  SSL_ARGS=(--ssl-verify "${SSL_CERT_FILE}")
fi

echo "[1/4] Creating/updating '${ENV_NAME}' environment from ${ENV_YAML} using ${SOLVER_BIN}..."
if "${SOLVER_BIN}" env list | awk '{print $1}' | grep -qx "${ENV_NAME}"; then
  "${SOLVER_BIN}" env update -n "${ENV_NAME}" -f "${ENV_YAML}" --prune "${SSL_ARGS[@]}"
else
  if [[ "${SOLVER_BIN}" == "mamba" ]]; then
    mamba env create -y --strict-channel-priority "${SSL_ARGS[@]}" -f "${ENV_YAML}" -n "${ENV_NAME}"
  else
    conda env create -y -f "${ENV_YAML}" -n "${ENV_NAME}"
  fi
fi

echo "[2/4] Building release dddh-core with $(cargo --version)..."
(cd "${RUST_DIR}" && cargo test --release && cargo build --release)

echo "[3/4] Installing dddh-core and dddh wrapper into ${ENV_NAME}/bin..."
TARGET_PREFIX="$("${SOLVER_BIN}" run -n "${ENV_NAME}" bash -c 'echo "${CONDA_PREFIX}"')"
if [[ -z "${TARGET_PREFIX}" || ! -d "${TARGET_PREFIX}/bin" ]]; then
  echo "ERROR: Failed locating CONDA_PREFIX for '${ENV_NAME}'." >&2
  exit 1
fi
install -m 0755 "${RUST_DIR}/target/release/dddh-core" "${TARGET_PREFIX}/bin/dddh-core"
chmod 0755 "${REPO_ROOT}/02_scripts/cli/dddh"
ln -sf "${REPO_ROOT}/02_scripts/cli/dddh" "${TARGET_PREFIX}/bin/dddh"

echo "[4/4] Running strict-env verification suite inside '${ENV_NAME}'..."
"${SOLVER_BIN}" run -n "${ENV_NAME}" bash "${REPO_ROOT}/02_scripts/tests/run_tests.sh" --strict-env

echo "=== MetaCentrum / Portable Setup Complete ==="
