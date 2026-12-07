# Release & Push Verification Gate (`05_admin/verify_and_push.sh`)

To guarantee every commit pushed to `origin/main` compiles cleanly without warnings, passes strict-environment end-to-end validation, and obeys repository hygiene/secret rules, pushes to GitHub should run through [`05_admin/verify_and_push.sh`](verify_and_push.sh).

## Fail-Closed 6-Gate Checklist

1. **Gate 1 — Branch, Remote, & Clean Tree:** Requires `HEAD` to be `main`, `origin` remote to point to `kadutrufen/dDDH`, and `git status --porcelain` to be empty.
2. **Gate 2 — Zero-Warning Rust Build & Conda Binary Parity:** Compiles [`02_scripts/core_rust/`](../02_scripts/core_rust/Cargo.toml) with `RUSTFLAGS="-D warnings" cargo test --release && cargo build --release`, and verifies exact `sha256sum` parity between `target/release/dddh-core` and `$CONDA_PREFIX/bin/dddh-core` as well as [`02_scripts/cli/dddh`](../02_scripts/cli/dddh) and `$CONDA_PREFIX/bin/dddh`.
3. **Gate 3 — Strict-Env Integration Suite:** Runs `mamba run -n dddh bash 02_scripts/tests/run_tests.sh --strict-env` and confirms the working tree remains clean afterward.
4. **Gate 4 — Path & Variable-Naming Hygiene:** Rejects any literal user home path matches (`git grep`) and rejects cryptic 1–3 character variable bindings across all tracked `.rs`, `.R`, `.sh`, `.nf`, and CLI scripts.
5. **Gate 5 — Repository Size & Secret Guard:** Rejects any tracked file larger than 5 MB or matching GitHub token / private-key patterns.
6. **Gate 6 — Safe Fast-Forward Push:** Executes `GIT_TERMINAL_PROMPT=0 git push -u origin main` (never `--force` or `--force-with-lease`). Supports `--dry-run` to validate Gates 1–5 + `git push --dry-run origin main` before pushing.

## Usage

```bash
# Dry-run all local checks + remote fast-forward probe without pushing
bash 05_admin/verify_and_push.sh --dry-run

# Verify all 6 gates and push `main` to origin
bash 05_admin/verify_and_push.sh
```

If non-interactive GitHub authentication is unavailable in the current shell, Gates 1–5 complete cleanly and Gate 6 exits with instructions to run `gh auth login` (or configure SSH authentication) without modifying Git history or credentials.
