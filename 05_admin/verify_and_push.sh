#!/usr/bin/env bash
set -euo pipefail

# verify_and_push.sh — Deterministic fail-closed 6-gate release & Git push gate for `main`.
# Requires:
#   Gate 1: Branch == main, origin == kadutrufen/dDDH, clean git status
#   Gate 2: RUSTFLAGS="-D warnings" cargo test/build --release + conda bin SHA-256 parity
#   Gate 3: mamba/conda run -n dddh bash 02_scripts/tests/run_tests.sh --strict-env (+ still clean)
#   Gate 4: Zero forbidden home paths & zero 1-3 letter variable bindings in tracked source files
#   Gate 5: Zero tracked files > 5 MB & zero secret/token patterns
#   Gate 6: Non-interactive fast-forward `git push` (or `--dry-run`) without `--force`

DRY_RUN_MODE=0
while [[ $# -gt 0 ]]; do
  case "$1" in
    --dry-run)
      DRY_RUN_MODE=1
      shift
      ;;
    -h|--help)
      echo "Usage: bash 05_admin/verify_and_push.sh [--dry-run]"
      exit 0
      ;;
    *)
      echo "ERROR: Unknown option '$1'. Supported: --dry-run" >&2
      exit 1
      ;;
  esac
done

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "${REPO_ROOT}"

RUST_DIR="${REPO_ROOT}/02_scripts/core_rust"
ENV_NAME="${DDDH_ENV_NAME:-dddh}"

if command -v mamba >/dev/null 2>&1; then
  SOLVER_BIN="mamba"
elif command -v conda >/dev/null 2>&1; then
  SOLVER_BIN="conda"
else
  echo "FAIL: Neither mamba nor conda found on PATH." >&2
  exit 1
fi

if command -v cargo >/dev/null 2>&1; then
  CARGO_BIN="$(command -v cargo)"
elif [[ -x "${HOME}/.cargo/bin/cargo" ]]; then
  CARGO_BIN="${HOME}/.cargo/bin/cargo"
else
  echo "FAIL: Rust cargo toolchain not found on PATH or \$HOME/.cargo/bin." >&2
  exit 1
fi

echo "=== Gate 1/6: Branch, Remote, & Clean Working Tree ==="
CURRENT_BRANCH="$(git rev-parse --abbrev-ref HEAD)"
if [[ "${CURRENT_BRANCH}" != "main" ]]; then
  echo "FAIL (Gate 1): Current branch is '${CURRENT_BRANCH}', expected 'main'." >&2
  exit 1
fi

ORIGIN_URL="$(git remote get-url origin 2>/dev/null || true)"
if [[ ! "${ORIGIN_URL}" =~ kadutrufen/dDDH(\.git)?$ ]]; then
  echo "FAIL (Gate 1): Remote 'origin' is '${ORIGIN_URL}', expected kadutrufen/dDDH." >&2
  exit 1
fi

INITIAL_DIRTY="$(git status --porcelain)"
if [[ -n "${INITIAL_DIRTY}" ]]; then
  echo "FAIL (Gate 1): Working tree is not clean. Commit or stash changes first:" >&2
  echo "${INITIAL_DIRTY}" >&2
  exit 1
fi
echo "PASS (Gate 1): branch=main | origin=${ORIGIN_URL} | clean working tree"

echo "=== Gate 2/6: Zero-Warning Rust Build & Conda Binary Parity ==="
(
  cd "${RUST_DIR}" && \
  RUSTFLAGS="-D warnings" "${CARGO_BIN}" test --release && \
  RUSTFLAGS="-D warnings" "${CARGO_BIN}" build --release
)

TARGET_PREFIX="$("${SOLVER_BIN}" run -n "${ENV_NAME}" bash -c 'echo "${CONDA_PREFIX}"')"
if [[ -z "${TARGET_PREFIX}" || ! -d "${TARGET_PREFIX}/bin" ]]; then
  echo "FAIL (Gate 2): Could not resolve CONDA_PREFIX for environment '${ENV_NAME}'." >&2
  exit 1
fi

RELEASE_CORE_BIN="${RUST_DIR}/target/release/dddh-core"
INSTALLED_CORE_BIN="${TARGET_PREFIX}/bin/dddh-core"
REPO_WRAPPER_BIN="${REPO_ROOT}/02_scripts/cli/dddh"
INSTALLED_WRAPPER_BIN="${TARGET_PREFIX}/bin/dddh"

if [[ ! -x "${INSTALLED_CORE_BIN}" ]]; then
  echo "FAIL (Gate 2): Missing executable '${INSTALLED_CORE_BIN}'. Install release binary first." >&2
  exit 1
fi
if [[ ! -x "${INSTALLED_WRAPPER_BIN}" ]]; then
  echo "FAIL (Gate 2): Missing executable '${INSTALLED_WRAPPER_BIN}'. Install/symlink wrapper first." >&2
  exit 1
fi

CORE_BUILT_SHA="$(sha256sum "${RELEASE_CORE_BIN}" | awk '{print $1}')"
CORE_INSTALLED_SHA="$(sha256sum "${INSTALLED_CORE_BIN}" | awk '{print $1}')"
if [[ "${CORE_BUILT_SHA}" != "${CORE_INSTALLED_SHA}" ]]; then
  echo "FAIL (Gate 2): Binary mismatch between target/release/dddh-core (${CORE_BUILT_SHA}) and ${INSTALLED_CORE_BIN} (${CORE_INSTALLED_SHA})." >&2
  exit 1
fi

WRAPPER_REPO_SHA="$(sha256sum "${REPO_WRAPPER_BIN}" | awk '{print $1}')"
WRAPPER_INSTALLED_SHA="$(sha256sum "${INSTALLED_WRAPPER_BIN}" | awk '{print $1}')"
if [[ "${WRAPPER_REPO_SHA}" != "${WRAPPER_INSTALLED_SHA}" ]]; then
  echo "FAIL (Gate 2): Wrapper mismatch between 02_scripts/cli/dddh (${WRAPPER_REPO_SHA}) and ${INSTALLED_WRAPPER_BIN} (${WRAPPER_INSTALLED_SHA})." >&2
  exit 1
fi
echo "PASS (Gate 2): zero-warning cargo test/build OK | dddh-core sha256=${CORE_BUILT_SHA} | dddh parity OK"

echo "=== Gate 3/6: Strict-Env Integration Test Suite ==="
"${SOLVER_BIN}" run -n "${ENV_NAME}" bash "${REPO_ROOT}/02_scripts/tests/run_tests.sh" --strict-env
POST_TEST_DIRTY="$(git status --porcelain)"
if [[ -n "${POST_TEST_DIRTY}" ]]; then
  echo "FAIL (Gate 3): Working tree became dirty during run_tests.sh:" >&2
  echo "${POST_TEST_DIRTY}" >&2
  exit 1
fi
echo "PASS (Gate 3): run_tests.sh --strict-env passed cleanly with clean git status"

echo "=== Gate 4/6: Path & Variable-Naming Hygiene Audit ==="
FORBIDDEN_HOME_PREFIX="/""home/"
if HOME_MATCHES="$(git grep -n "${FORBIDDEN_HOME_PREFIX}")"; then
  echo "FAIL (Gate 4): Found forbidden hardcoded home path in tracked files:" >&2
  echo "${HOME_MATCHES}" >&2
  exit 1
fi

"${SOLVER_BIN}" run -n "${ENV_NAME}" Rscript - <<'RSCRIPT'
tracked_files <- system2("git", "ls-files", stdout = TRUE)
source_files <- tracked_files[
  grepl("\\.(rs|R|sh|nf)$", tracked_files) | tracked_files == "02_scripts/cli/dddh"
]

rust_allow <- c("Ok", "Err", "mut", "ref")
r_allow <- c("d0", "d4", "d6", "n", "df", "mae")
sh_allow <- c("IFS", "OFS", "NR", "NF", "FNR", "RS", "FS")

all_violations <- character(0)

audit_r_lines <- function(lines_vec, file_label) {
  hits_vec <- character(0)
  for (line_num in seq_along(lines_vec)) {
    code_line <- sub("#.*$", "", lines_vec[line_num])
    assign_matches <- regmatches(
      code_line,
      gregexpr("(?<![A-Za-z0-9_.])([A-Za-z_.][A-Za-z0-9_.]*)\\s*(?:<-|<<-)", code_line, perl = TRUE)
    )[[1]]
    for (matched_token in assign_matches) {
      var_name <- trimws(sub("(?:<-|<<-)$", "", matched_token))
      clean_var <- sub("^\\.+", "", var_name)
      if (nzchar(clean_var) && nchar(clean_var) <= 3L && !(clean_var %in% r_allow)) {
        hits_vec <- c(hits_vec, sprintf("%s:%d:%s", file_label, line_num, var_name))
      }
    }
    for_matches <- regmatches(
      code_line,
      gregexpr("\\bfor\\s*\\(\\s*([A-Za-z_.][A-Za-z0-9_.]*)\\s+in\\b", code_line, perl = TRUE)
    )[[1]]
    for (matched_token in for_matches) {
      var_name <- sub("^for\\s*\\(\\s*", "", sub("\\s+in$", "", matched_token))
      clean_var <- sub("^\\.+", "", var_name)
      if (nzchar(clean_var) && nchar(clean_var) <= 3L && !(clean_var %in% r_allow)) {
        hits_vec <- c(hits_vec, sprintf("%s:%d:for(%s)", file_label, line_num, var_name))
      }
    }
  }
  hits_vec
}

for (file_path in source_files) {
  lines_vec <- readLines(file_path, warn = FALSE)
  if (grepl("\\.rs$", file_path)) {
    for (line_num in seq_along(lines_vec)) {
      code_line <- sub("//.*$", "", lines_vec[line_num])
      matches <- regmatches(
        code_line,
        gregexpr("\\b(?:let\\s+(?:mut\\s+)?|for\\s+)([A-Za-z_][A-Za-z0-9_]*)\\b", code_line, perl = TRUE)
      )[[1]]
      for (matched_token in matches) {
        var_name <- sub("^(?:let\\s+(?:mut\\s+)?|for\\s+)", "", matched_token, perl = TRUE)
        clean_var <- sub("^_+", "", var_name)
        if (nzchar(clean_var) && nchar(clean_var) <= 3L && !(var_name %in% rust_allow)) {
          all_violations <- c(all_violations, sprintf("%s:%d:%s", file_path, line_num, var_name))
        }
      }
    }
  } else if (grepl("\\.R$", file_path)) {
    all_violations <- c(all_violations, audit_r_lines(lines_vec, file_path))
  } else if (grepl("\\.sh$", file_path) || file_path == "02_scripts/cli/dddh") {
    in_rscript <- FALSE
    r_chunk_lines <- character(0)
    r_chunk_indices <- integer(0)
    for (line_num in seq_along(lines_vec)) {
      raw_line <- lines_vec[line_num]
      if (grepl("<<\\s*['\"]?RSCRIPT['\"]?", raw_line)) {
        in_rscript <- TRUE
        next
      }
      if (in_rscript && trimws(raw_line) == "RSCRIPT") {
        in_rscript <- FALSE
        next
      }
      if (in_rscript) {
        r_chunk_lines <- c(r_chunk_lines, raw_line)
        r_chunk_indices <- c(r_chunk_indices, line_num)
        next
      }
      code_line <- sub("#.*$", "", raw_line)
      assign_matches <- regmatches(
        code_line,
        gregexpr("(?:^|[;\\s])(?:local\\s+|export\\s+)?([A-Za-z_][A-Za-z0-9_]*)=", code_line, perl = TRUE)
      )[[1]]
      for (matched_token in assign_matches) {
        var_name <- sub("=$", "", sub("^(?:[;\\s]+)?(?:local\\s+|export\\s+)?", "", matched_token, perl = TRUE))
        if (nchar(var_name) <= 3L && !(var_name %in% sh_allow)) {
          all_violations <- c(all_violations, sprintf("%s:%d:%s", file_path, line_num, var_name))
        }
      }
      for_matches <- regmatches(
        code_line,
        gregexpr("\\bfor\\s+([A-Za-z_][A-Za-z0-9_]*)\\s+in\\b", code_line, perl = TRUE)
      )[[1]]
      for (matched_token in for_matches) {
        var_name <- sub("^for\\s+", "", sub("\\s+in$", "", matched_token))
        if (nchar(var_name) <= 3L && !(var_name %in% sh_allow)) {
          all_violations <- c(all_violations, sprintf("%s:%d:for(%s)", file_path, line_num, var_name))
        }
      }
    }
    if (length(r_chunk_lines) > 0L) {
      r_hits <- audit_r_lines(r_chunk_lines, paste0(file_path, "(R)"))
      all_violations <- c(all_violations, r_hits)
    }
  } else if (grepl("\\.nf$", file_path)) {
    for (line_num in seq_along(lines_vec)) {
      code_line <- sub("//.*$", "", lines_vec[line_num])
      def_matches <- regmatches(
        code_line,
        gregexpr("\\bdef\\s+([A-Za-z_][A-Za-z0-9_]*)\\b", code_line, perl = TRUE)
      )[[1]]
      for (matched_token in def_matches) {
        var_name <- sub("^def\\s+", "", matched_token)
        if (nchar(var_name) <= 3L) {
          all_violations <- c(all_violations, sprintf("%s:%d:%s", file_path, line_num, var_name))
        }
      }
    }
  }
}

if (length(all_violations) > 0L) {
  cat("FAIL (Gate 4): Found cryptic 1-3 character variable binding(s):\n", file = stderr())
  cat(paste(" ", all_violations, collapse = "\n"), "\n", file = stderr())
  quit(status = 1L)
}
cat(sprintf("PASS (Gate 4a): 0 home paths & 0 cryptic variable bindings across %d tracked Rust/R/Bash/Nextflow files\n", length(source_files)))
RSCRIPT

if ! command -v python3 >/dev/null 2>&1; then
  echo "FAIL (Gate 4b): python3 is required for AST auditing of tracked .py files" >&2
  exit 1
fi
python3 - <<'PYEOF'
import ast
import pathlib
import subprocess
import sys

tracked_python_files = [
    file_item for file_item in subprocess.check_output(["git", "ls-files", "*.py"], text=True).splitlines()
    if file_item.strip() and pathlib.Path(file_item).is_file()
]
python_allowlist = {"_", "cls"}
python_violations = []

for python_file in tracked_python_files:
    source_text = pathlib.Path(python_file).read_text(encoding="utf-8")
    syntax_tree = ast.parse(source_text, filename=python_file)
    for syntax_node in ast.walk(syntax_tree):
        if isinstance(syntax_node, ast.Name) and isinstance(syntax_node.ctx, ast.Store):
            cleaned_name = syntax_node.id.lstrip("_")
            if cleaned_name and len(cleaned_name) <= 3 and syntax_node.id not in python_allowlist:
                python_violations.append(f"{python_file}:{syntax_node.lineno}:{syntax_node.id}")
        elif isinstance(syntax_node, ast.arg):
            cleaned_name = syntax_node.arg.lstrip("_")
            if cleaned_name and len(cleaned_name) <= 3 and syntax_node.arg not in python_allowlist:
                python_violations.append(f"{python_file}:{syntax_node.lineno}:arg({syntax_node.arg})")
        elif isinstance(syntax_node, (ast.FunctionDef, ast.AsyncFunctionDef)):
            if not (syntax_node.name.startswith("__") and syntax_node.name.endswith("__")):
                cleaned_name = syntax_node.name.lstrip("_")
                if cleaned_name and len(cleaned_name) <= 3 and syntax_node.name not in python_allowlist:
                    python_violations.append(f"{python_file}:{syntax_node.lineno}:def({syntax_node.name})")
        elif isinstance(syntax_node, ast.ExceptHandler) and syntax_node.name:
            cleaned_name = syntax_node.name.lstrip("_")
            if cleaned_name and len(cleaned_name) <= 3 and syntax_node.name not in python_allowlist:
                python_violations.append(f"{python_file}:{syntax_node.lineno}:except({syntax_node.name})")

if python_violations:
    print("FAIL (Gate 4b): Found cryptic 1-3 character Python binding(s):", file=sys.stderr)
    for violation_entry in sorted(set(python_violations)):
        print(f"  {violation_entry}", file=sys.stderr)
    sys.exit(1)

print(f"PASS (Gate 4b): 0 cryptic variable/parameter bindings across {len(tracked_python_files)} tracked Python file(s) (AST)")
PYEOF

echo "=== Gate 5/6: Repository Size (<= 5 MB) & Secret Pattern Guard ==="
"${SOLVER_BIN}" run -n "${ENV_NAME}" Rscript - <<'RSCRIPT'
tracked_files <- system2("git", "ls-files", stdout = TRUE)
existing_files <- tracked_files[file.exists(tracked_files)]
file_sizes <- file.info(existing_files)$size
oversized_mask <- is.finite(file_sizes) & file_sizes > (5 * 1024 * 1024)
if (any(oversized_mask)) {
  oversized_entries <- sprintf("%s (%.2f MB)", existing_files[oversized_mask], file_sizes[oversized_mask] / (1024 * 1024))
  cat("FAIL (Gate 5): Tracked file(s) exceed 5 MB:\n", file = stderr())
  cat(paste(" ", oversized_entries, collapse = "\n"), "\n", file = stderr())
  quit(status = 1L)
}
cat(sprintf("PASS (Gate 5a): All %d tracked files are <= 5.00 MB\n", length(existing_files)))
RSCRIPT

SECRET_REGEX="ghp""_[A-Za-z0-9]{20,}|github_""pat_[A-Za-z0-9_]{20,}|-----BEGIN (RSA|OPENSSH|EC|DSA) PRIVATE ""KEY-----"
if SECRET_HITS="$(git grep -nE "${SECRET_REGEX}")"; then
  echo "FAIL (Gate 5): Potential credential/secret detected in tracked files:" >&2
  echo "${SECRET_HITS}" >&2
  exit 1
fi
echo "PASS (Gate 5b): 0 credential/secret patterns detected in tracked files"

echo "=== Gate 6/6: Safe Fast-Forward Push (origin main) ==="
if [[ "${DRY_RUN_MODE}" -eq 1 ]]; then
  echo "Running non-interactive dry-run: GIT_TERMINAL_PROMPT=0 git push --dry-run origin main"
  set +e
  PUSH_OUTPUT="$(GIT_TERMINAL_PROMPT=0 git push --dry-run origin main 2>&1)"
  PUSH_EXIT_CODE=$?
  set -e
else
  echo "Running non-interactive fast-forward push: GIT_TERMINAL_PROMPT=0 git push -u origin main"
  set +e
  PUSH_OUTPUT="$(GIT_TERMINAL_PROMPT=0 git push -u origin main 2>&1)"
  PUSH_EXIT_CODE=$?
  set -e
fi

if [[ "${PUSH_EXIT_CODE}" -ne 0 ]]; then
  echo "FAIL (Gate 6): git push exited with status ${PUSH_EXIT_CODE}:" >&2
  echo "${PUSH_OUTPUT}" >&2
  echo "" >&2
  echo "Remediation: Gates 1-5 passed, so local history was not altered. If authentication failed," >&2
  echo "authenticate non-interactively (e.g., 'gh auth login && gh auth setup-git' or configure an SSH key)" >&2
  echo "and re-run: bash 05_admin/verify_and_push.sh" >&2
  exit "${PUSH_EXIT_CODE}"
fi

echo "${PUSH_OUTPUT}"
if [[ "${DRY_RUN_MODE}" -eq 1 ]]; then
  echo "PASS (Gate 6): --dry-run succeeded cleanly (remote fast-forward verified)"
else
  echo "PASS (Gate 6): Pushed 'main' cleanly to ${ORIGIN_URL}"
fi
