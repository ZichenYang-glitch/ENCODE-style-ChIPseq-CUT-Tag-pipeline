# Public release candidate

Run the export in the locked Linux CI environment with Python 3.12. The output directory must be new. Git supplies the input files, executable modes and the relative link to the 20 Conda locks. Save the JSON receipt beside the candidate.

```sh
python scripts/export_public_repo.py --commit HEAD --output ../helixweave > ../export.json
cd ../helixweave
git init -q
git add .
git commit -qm "Public release candidate"
```

Build the Core wheel first. Building the frontend produces a verified UI wheel on the next Python build. Use separate wheel directories because the two distributions have the same filename.

```sh
python -m pip wheel --no-index --no-deps --no-build-isolation -w ../core .
npm --prefix frontend ci
npm --prefix frontend run build
python -m pip wheel --no-index --no-deps --no-build-isolation -w ../ui .
python scripts/audit_public_release_sbom.py --core-wheel ../core/*.whl --ui-wheel ../ui/*.whl --dist frontend/dist --sbom ../sbom.cdx.json
```

Install each wheel in a fresh environment outside the checkout, with the API dependencies for workflow commands. Run the deterministic suite against an editable installation of the candidate in its own locked CI environment.

```sh
python3 -I -S scripts/checkout_bootstrap.py --repository-root . pytest
```

## Refresh the dependency inventory

The Python resolution in `scripts/public_release_data/python.json` targets Linux x86-64 and CPython 3.12. Refresh it from pip's installation report with all project extras and build requirements selected. Record each artifact URL, SHA-256, version, dependencies and reviewed SPDX license. The audit evaluates the dependency markers and extras from the project metadata against that resolution. For the frontend, commit both npm manifests together. The SBOM includes the integrity digests from the lockfile, including optional platform packages.

The Quickstart and runner inventories use the exact artifact URLs in the CI and runner Conda locks. Review the package metadata for changed coordinates before updating `scripts/public_release_data/conda-licenses.json`. The SBOM identifies external Conda packages individually and identifies base and service images by the references in the container definitions. Their OS package inventories depend on the resolved image digests. An audit of a built image requires its digest and layer inventory.

Regenerate the notices after reviewing a dependency change, then run the two-wheel audit above.

```sh
python scripts/audit_public_release_sbom.py --source-only --write-notices --sbom ../source.cdx.json
git diff -- THIRD_PARTY_NOTICES
```
