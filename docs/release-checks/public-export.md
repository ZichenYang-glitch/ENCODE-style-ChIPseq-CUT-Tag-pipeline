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
