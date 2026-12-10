# Release Checklist for `v0.1.0` & Bioconda Submission (`recipes/dddh`)

Run these steps sequentially from the repository root once all 5 star-hub CSV exports return from the GGDC 3.0 web server (staged under `04_results/ggdc_holdout_bundles/UPLOAD_CHECKLIST.md`).

---

## 1. Score the Independent External Holdout Panel (Zero Refitting)

Save the 5 returned GGDC 3.0 CSV files inside `04_results/ggdc_holdout_results/`, then run the pre-registered out-of-sample scorer (verifies 0 overlap with `milestone2_n56_manifest.tsv` and `calibration_status == "GGDC3_VALIDATED_N56"` without refitting):

```bash
mkdir -p 04_results/ggdc_holdout_results

mamba run -n dddh Rscript 02_scripts/R/evaluate_external_holdout.R \
  --ggdc-csv-dir 04_results/ggdc_holdout_results \
  --manifest-in 01_data/ggdc_benchmark/holdout_external_manifest.tsv \
  --local-tsv 01_data/ggdc_benchmark/holdout_external_local_predictions.tsv \
  --train-manifest 01_data/ggdc_benchmark/milestone2_n56_manifest.tsv \
  --out-dir 04_results/ggdc_holdout_evaluation

cat 04_results/ggdc_holdout_evaluation/holdout_evaluation_report.md
```

Overlay the 35 scored external holdout pairs directly onto Figure 1 (`ggdc_validation_figure.{pdf,png}`):

```bash
mamba run -n dddh Rscript 02_scripts/R/plot_ggdc_validation.R \
  --holdout-pairs-tsv 04_results/ggdc_holdout_evaluation/holdout_pair_comparison.tsv
```

Confirm all holdout acceptance targets (Stage A `d4` MAE/r, Stage B Formula 2 dDDH% MAE/LoA, Model C.I. empirical coverage, `Prob(DDH >= 70%)` MAE, and 70%/79% boundary concordance). If you also update `README.md` or `03_docs/DECISIONS.md` with the external holdout numbers, commit and push through `bash 05_admin/verify_and_push.sh` before tagging.

---

## 2. Create and Push the Annotated `v0.1.0` Release Tag

Verify GitHub Actions CI is green on `main`, ensure the working tree is clean, and push the annotated tag:

```bash
git checkout main
git pull --ff-only origin main
git status --short

git tag -a v0.1.0 -m "dDDH v0.1.0: pure-std Rust GBDP core calibrated against GGDC 3.0 (zero-R runtime)"
git push origin v0.1.0
```

Optionally publish a matching GitHub Release for `v0.1.0` via `gh release create v0.1.0 --title "dDDH v0.1.0" --generate-notes`.

---

## 3. Fetch the Tag Tarball SHA-256 and Pin `meta.yaml`

Compute the SHA-256 digest of GitHub's immutable source tarball for `v0.1.0` and replace `TODO_FILL_SHA256_AFTER_TAG_V0_1_0` in `05_admin/bioconda/meta.yaml`:

```bash
TARBALL_URL="https://github.com/kadutrufen/dDDH/archive/refs/tags/v0.1.0.tar.gz"
RELEASE_SHA256="$(curl -fsSL "${TARBALL_URL}" | sha256sum | awk '{print $1}')"
echo "v0.1.0 tarball sha256: ${RELEASE_SHA256}"

python3 - "${RELEASE_SHA256}" <<'PYEOF'
import pathlib, sys
digest_value = sys.argv[1]
meta_path = pathlib.Path("05_admin/bioconda/meta.yaml")
updated_text = meta_path.read_text(encoding="utf-8").replace("TODO_FILL_SHA256_AFTER_TAG_V0_1_0", digest_value, 1)
meta_path.write_text(updated_text, encoding="utf-8")
PYEOF

python3 05_admin/bioconda/check_recipe_schema.py 05_admin/bioconda/meta.yaml
```

*(Optionally commit the pinned digest back to `main` via `git add 05_admin/bioconda/meta.yaml && git commit -m "Pin v0.1.0 release tarball SHA-256 in Bioconda recipe" && bash 05_admin/verify_and_push.sh`.)*

---

## 4. Fork & Open the `recipes/dddh/` PR on `bioconda/bioconda-recipes`

Key reviewer notes already satisfied by this repository:
- **Zero-R lean runtime:** Only `blast >=2.12` and `skani >=0.3` are listed under `requirements.run`.
- **Zero third-party Rust crates:** `02_scripts/core_rust` uses only the Rust standard library (`Cargo.toml` has no `[dependencies]` and `Cargo.lock` is tracked), so `cargo install --no-track --locked` works fully offline (`CARGO_NET_OFFLINE=true`) without `cargo-bundle-licenses`.
- **macOS (`osx-64` / `osx-arm64`) & Linux portability:** `02_scripts/cli/dddh` and `05_admin/bioconda/build.sh` avoid GNU-only flags (`readlink -f`, `sed -i`, `stat -c`, `install -D`) and bash 4+ syntax, guard empty array expansion for stock macOS bash 3.2 under `set -u`, and use portable `mktemp -d` fallback in `meta.yaml`. No `skip: true # [osx]` is required unless Bioconda CI flags a transitive solver gap on `blast`/`skani` for macOS.
- **License & exports:** `LICENSE` (MIT) is tracked at repository root and `build.run_exports` pins `dddh` with `max_pin='x.x'`.

Copy the recipe into a clean fork of `bioconda/bioconda-recipes`, lint it with `bioconda-utils`, and submit the PR:

```bash
# Clone your fork (or create one first with: gh repo fork bioconda/bioconda-recipes --clone=false)
git clone https://github.com/kadutrufen/bioconda-recipes.git ../bioconda-recipes
DDDH_ROOT="$(pwd)"

cd ../bioconda-recipes
git checkout -b add-dddh-0.1.0
mkdir -p recipes/dddh
cp "${DDDH_ROOT}/05_admin/bioconda/meta.yaml" recipes/dddh/meta.yaml
cp "${DDDH_ROOT}/05_admin/bioconda/build.sh" recipes/dddh/build.sh
chmod +x recipes/dddh/build.sh

# Run official Bioconda linter (inside an environment with bioconda-utils installed)
bioconda-utils lint --git-range master

# Optional local containerized build matching Bioconda Azure/CircleCI
bioconda-utils build --docker --mulled-test --git-range master

git add recipes/dddh/meta.yaml recipes/dddh/build.sh
git commit -m "Add dddh 0.1.0 recipe"
git push -u origin add-dddh-0.1.0
gh pr create --repo bioconda/bioconda-recipes \
  --title "Add dddh 0.1.0" \
  --body "Adds \`dddh\` v0.1.0: pure-std Rust GBDP Formula 2 (d4) dDDH estimator calibrated against GGDC 3.0 with a minimal zero-R runtime (\`blast >=2.12\`, \`skani >=0.3\`)."
```

---

## 5. Optional Live Cluster Check (MetaCentrum PBS Pro)

After SSHing into a MetaCentrum frontend (`skirit` / `tarkil`):

```bash
bash 05_admin/test_metacentrum_pbs.sh --profile pbs_metacentrum
```
