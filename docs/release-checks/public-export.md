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

Install each wheel in a fresh environment outside the checkout, with the API dependencies for workflow commands. For the deterministic tests, activate the candidate's `ci-fast.lock` environment. Install the candidate there and create the separate locked environment that reads the indexed browser fixtures.

```sh
python3 -m pip install --no-index --no-deps --no-build-isolation -e '.[api]'
fixture_prefix=$(mktemp -d)
conda create --yes --prefix "$fixture_prefix" --file workflow/envs/deeptools.lock
export WASHU_FIXTURE_PYTHON="$fixture_prefix/bin/python"
"$WASHU_FIXTURE_PYTHON" -I -c "import pysam, pyBigWig"
python3 -I -S scripts/checkout_bootstrap.py --repository-root . pytest
```

## Refresh the dependency inventory

The Python resolution in `scripts/public_release_data/python.json` targets Linux x86-64 and CPython 3.12. Refresh it from pip's installation report with all project extras and build requirements selected. Record each artifact URL, SHA-256, version, dependencies and reviewed SPDX license. The audit evaluates the dependency markers and extras from the project metadata against that resolution. For the frontend, commit both npm manifests together. The SBOM includes the integrity digests from the lockfile, including optional platform packages.

Vite emits `THIRD_PARTY_NOTICES.txt` into the production site. The Nginx image and the UI wheel both distribute this file. After updating the npm lock, run `npm --prefix frontend ci` and `npm --prefix frontend run notices:update`. Review the changes to `frontend/notices/THIRD_PARTY_NOTICES.txt`. It includes the copyright and permission texts from the installed runtime packages, modules included in the output chunks, and Vite's bundled helpers. The rjsf and uiw tarballs omit their license files. Their version-specific copies under `frontend/notices/` come from the tagged upstream sources. [rjsf 6.6.2](https://github.com/rjsf-team/react-jsonschema-form/blob/v6.6.2/LICENSE.md) · [uiw 4.25.11](https://github.com/uiwjs/react-codemirror/blob/v4.25.11/LICENSE)

The Quickstart and runner inventories use the exact artifact URLs in the CI and runner Conda locks. The SBOM dependency graph for `containers/Apptainer.runner.def` links its actual base image and each artifact in the explicit lock installed by its `%post` section. Review a change to that definition alongside `scripts/public_release_data/policy.json`. Review the package metadata for changed coordinates before updating `scripts/public_release_data/conda-licenses.json`. The base and service images have OS package inventories that depend on their resolved digests. An audit of a built image requires its digest and layer inventory.

Regenerate the notices after reviewing a dependency change, then run the two-wheel audit above.

```sh
python scripts/audit_public_release_sbom.py --source-only --write-notices --sbom ../source.cdx.json
git diff -- THIRD_PARTY_NOTICES
```
