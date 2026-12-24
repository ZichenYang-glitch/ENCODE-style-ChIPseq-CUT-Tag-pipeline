# Manage local Workflow Pack versions

For first installation, see the [lab user guide](../../packaging/linux/GUIDE.md).
The designated Linux account can confirm `init DIR --pack PACK --config SITE` or
`pack install PACK --config SITE` once at the terminal. Press Enter to cancel.
Use `--json` for a read-only plan. Passing only `--pack PACK` to `init DIR`
inspects the candidate without a site template.

For a single `.py` or Snakefile, see the [local script example](../../packaging/linux/SITE.md#从本地脚本接入).
Use `pack scaffold report.py --out my-report`, then select the site's local
interpreter with `pack install my-report --profile local.json` in the directory
containing `site.json`. For a new local site use
`init DIR --pack my-report --profile local.json`. Both commands save a new
configuration. Load it at the next service start.

Keep the default Pack at the top level of `site.json`. Use `ReadOnlyPacks` for
browsing and `ExecutionPacks` for additional executable versions and recovery.
Single-Pack sites can omit both arrays.
**Restart `serve` after changing execution settings or references.**

## Linux command ownership

The Linux kit supplies the `helixweave` command and its embedded workbench.
Both `./start-demo` and `./start-site` use the executable beside the launcher.
An older Python installation earlier on `PATH` must not change which binary
starts. Do not modify an existing environment or reuse an old demo database.

The Linux kit runs the CLI, embedded workbench and Packs without installing
the Python wheel or its SDK. The demo uses system Python for its launcher and
counting script. Add workflows through Packs and optional Hooks.

The Python wheel still provides `encode-validate`, `encode-manifest` and
`encode-dag`. Its `legacy` extra includes SQLAlchemy, Alembic and Argon2 for
historical storage and account checks, plus jsonschema for the Bulk comparison
adapter and asset checks. The former `api` and `llm-openai`
extras, platform launcher, API, web assets and Worker have retired. The wheel
registers no built-in adapters. Scientific comparisons use explicit adapters
until each Pack meets its acceptance criteria. The Python SDK, external plugin
discovery, self-tests and FASTQ example retired with P5. The
[frozen source](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/tree/560565346103b3e5702e54c7b612080955e08a85)
preserves the original interfaces.

For a packaging change, check the installed wheel's entry points. Run the
[offline demo](../../README.md#try-the-offline-demo) both with a clean `PATH`
and with the old command first. Each must publish `17` from `example.tsv`,
return the same result after restart and leave the old command untouched.

## Open a local site from the Linux package

Run `./start-site ../my-site/site.json` with a trusted deployment and its
existing account. Open the printed loopback address and sign in. Choose
**New Run** or **Resume Draft** on a ready workflow. In **Review**, use
**Check only** for a preview or **Prepare run** to validate inputs, save a snapshot
and prepare one Run. Wait for **Ready to start** before selecting **Start run**.

For a new site, run `./helixweave init ../my-site` from the unpacked kit.
Use an existing parent and a new directory name. To select the backend and
existing data directories in the same step, use this form on first use.

```sh
./helixweave init "../my site" --runtime apptainer --input-dir ../reads --reference-dir ../refs
```

Relative paths use your current directory. Use real directories outside the
demo, with the new site outside the input and reference roots. Only the
Docker and Apptainer programs are checked. The draft keeps your explicit
choice even when the program is missing. Automatic selection requires a single
backend across `PATH` and the service search path, with an executable the
service can use. For a non-system Apptainer installation, verify any proposed
`ApptainerPath` as described [below](#share-an-offline-image).

Use `--json` for the same result. `detected` lists shell matches and
`service_executable` reports executable file access under the draft settings.
`ready=false` and `service_checked=false` mean that service availability and
workflow readiness remain unverified. `next` is a separate `doctor` command
for the configured volumes and process isolation.

Both `init` and `./start-site --prepare ../my-site` use the same generator for
the private site and empty control, work and results directories. It combines
the bundled [Bulk execution settings](../../packs/bulk-rnaseq/site/execution-pack.json)
and [Nextflow example](../../packs/bulk-rnaseq/site/nextflow.json) with local
paths. If you have the installation summary and reference manifest, append
`--bulk ../pack.json ../reference.json` to either command to prefill the draft.
Follow the [package guide](../../packaging/linux/SITE.md#首次准备-bulk-站点)
to supply the remaining resources and an independently approved Pack lock.
Only `./start-site --bootstrap alice ../my-site/site.json` requests an initial
account. If bootstrap succeeded but startup failed, fix the reported problem
and restart without `--bootstrap`.

The launcher leaves existing files intact. Preparation must refuse an existing
destination. Unfilled template fields must be reported before asking for a
password. With a temporary synthetic deployment, check that the browser can
reach **Review** while the Run list is empty and read-only Packs remain
read-only. The original deployment file goes directly to `serve` for admission.

## Preview a local change

Run these commands on the site host after replacing the placeholders. They
work offline and preview changes by default. They leave `site.json`, Pack
files and Run records intact.

**Advanced registration with an explicit execution entry.** Supply one `ExecutionPacks` object as
`second.json`, using the [entry format below](#switch-the-active-version) for a new workflow ID.
Use absolute paths for `PackDir` and `SiteProfile`. Set `PackLockSHA256` and
provide the exact Pack version and digest from a separate approval record.
Specify only this Pack's settings and its approved `ReferenceRevisions` from
the existing registry. Omitting the list grants no references. A complete
deployment, a read-only registration or a recovery-only entry cannot supply
execution approval.

```text
helixweave pack add-execution second.json --config site.json --version <approved-version> --lock-sha256 <approved> --json
```

Review `reference_revisions` with the new ID and lock. If the default had
implicit access to the registry, the candidate records its existing selection
explicitly as shown in `default_reference_revisions`. No other entry changes.
The preview checks the installed entry, plan layout and selected reference
files. Startup and preflight still check the actual execution environment.

**Import a read-only Pack.** Keep `<dir>` available after import. The catalog
uses it in place. For `<approved>`, use the SHA-256 of `pack.lock.json` from
the site's independent approval record.

```text
helixweave pack import <dir> --config site.json --lock-sha256 <approved> --json
```

- A failed import writes no candidate. Restore the listed files from the
  approved release at their original relative paths, including generated files
  such as `workbench.schema.json`. Retry with the same digest.
- If the Pack needs a reference, the preview shows its contract, requested
  slots and `reference_candidates` in site order. Each candidate has a `name`
  and a `revision`. Two entries can have the same name. Use the revision ID.
  Discovery compares declarations without reading the reference files, so a
  candidate may still be missing files. An empty list means no declaration
  matches. A registry warning means the revision IDs could not be resolved.
- To check one candidate, repeat the preview with `--check-reference <revision>`
  before `--json`. Confirm `ok` and the exact `checked_reference`. If that
  revision fails, check the site registration and restore missing files before
  retrying. The command does not substitute another revision. Importing the
  read-only Pack never mounts a reference or enables execution.
- Import cannot replace an active executable or change the lock for the same
  ID and version. Importing a registered recovery lock leaves it recovery-only,
  even if a newer version is active.

**Disable a workflow.** Use the ID from `workflow.yaml`. You cannot disable
the default Pack directly. [Configure its replacement](#switch-the-active-version)
and keep the old version for recovery.

```text
helixweave pack disable <workflow-id> --config site.json --json
```

## Review and apply the candidate

Check `pack_id`, `version` and `lock_sha256` against the intended change.

| `action` | Effect after applying the change | `apply` |
| --- | --- | --- |
| `add` | List a new ID in `ReadOnlyPacks`. | `reload` |
| `add_execution` | Append one approved active entry to `ExecutionPacks`. | `restart` |
| `switch_execution` | Replace the active version in place and keep its previous settings for recovery. | `restart` |
| `replace` | Switch a read-only ID to a different version in a separate directory. | `reload` |
| `remove` | Remove the read-only listing. | `reload` |
| `recovery_only` | Set `RecoveryOnly` on the `ExecutionPacks` entry, keeping its settings for existing Runs. | `restart` |
| `unchanged` | Same ID and approved lock, or already recovery-only. No file to apply. | `none` |

1. If the preview shows a change, repeat it with `--out <new-site>` before
   `--json`. Choose a new filename beside `site.json`, outside Pack directories,
   site volumes and input scan roots. The command creates
   the file atomically and refuses to overwrite existing files. Check `written`.
2. Confirm that only the intended settings differ. If `site.json` has changed
   since the preview, start over. For an execution change, stop the old
   service before starting with the reviewed file. For a read-only reload,
   replace the original file by renaming the reviewed file over it.
3. Use your service manager to apply the change. For `reload`, send `SIGHUP`
   to the main `serve` process. For `restart` or an older server without
   `SIGHUP` support, restart the service.
4. Verify with `helixweave pack list --json` from an authenticated CLI.
   Read-only imports report `ready=false` and `PACK_READ_ONLY`. Disabled
   versions disappear from the list.

## Switch the active version

Only one version per workflow ID can accept new Runs. On a site already running
`sample-count` 1.0.0 and `extra-count`, prepare a separate directory and profile
for `sample-count` 2.0.0. Keep the old installation and profile available.
Put just the approved new execution entry in `next-count.json`. Replace the
placeholders with absolute paths and the approved lowercase SHA-256 of
`pack.lock.json`. The profile's absolute `Entry` must point into the new Pack.

```json
{
  "PackDir": "<sample-count-2>",
  "PackLockSHA256": "<approved>",
  "SiteProfile": "<sample-count-2-profile>",
  "ReferenceRevisions": []
}
```

Include this version's own `Hooks`, `PlanFiles`, `EngineParams` and `Outputs`
as needed. The [test counters](../../cmd/helixweave/catalog_execution_test.go)
in this example require no Hooks. Use the ID from `workflow.yaml` and the
version and digest from the independent approval record.

```text
helixweave pack switch-execution next-count.json --workflow sample-count --config site.json --version 2.0.0 --lock-sha256 <approved> --json
```

Compare `version`, `lock_sha256` and `reference_revisions` with the same fields
under `previous`. Expect 2.0.0 and 1.0.0 respectively, `action=switch_execution`,
`apply=restart` and `written=false`. To create the draft, repeat with
`--out site-next.json` and [review it before restarting](#review-and-apply-the-candidate).

The new version takes the same position, either at the top level or in
`ExecutionPacks`. The original settings move to the end of `ExecutionPacks`
with `RecoveryOnly` set to `true`. Existing recovery entries and `extra-count`
stay intact. Repeating against the draft returns `unchanged` and writes nothing.
The ID must already be active. A read-only or recovery-only lock cannot be
promoted. Use a distinct version for a different lock.

For a working copy of nf-core/rnaseq 3.26.0, see the
[Bulk Pack site example](../../packs/bulk-rnaseq/README.md#站点复用已安装的-nf-corernaseq-3260).
Bind the installed Git revision, then use the [offline preview](../../packs/bulk-rnaseq/README.md#断网预览)
to check the launcher, plugin and input visibility. Keep the Pack plan separate
from the upstream `test` profile. Preview submits no tasks and grants no execution approval.

## Share reference revisions

Define site revisions in `Reference` (one) or `References` (an array).
Select by unique `Version`. During a switch the command records the old
default's effective revisions explicitly for recovery. **An incoming execution
entry grants no references when its list is omitted or null**, even when it
will become the default. The following rules apply to the resulting site file.

| `ReferenceRevisions` | Default | Each `ExecutionPacks` entry |
| --- | --- | --- |
| Omitted or `null` | All site revisions | None |
| `[]` | None | None |
| `["v1"]` | Only `v1` | Only `v1` |

The counters above accept no references. If the site declares any, set
`"ReferenceRevisions": []` on the default counter.

For a **new workflow**, omit `--reference` on `pack install` or leave the
selection empty on `pack add-execution` to grant no revisions. Even a single
matching candidate needs explicit selection. A workflow requiring a reference
then reports `REFERENCE_UNAVAILABLE`. You can save a manual draft, but cannot
issue a run snapshot. Switching an active workflow to such a version is blocked.

To finish setup, register the compatible manifest if needed. For a pending
active entry, preview `pack install PACK --config SITE --reference v1 --json`
with the original Pack directory and the configuration that contains the entry.
Check `grant_reference` and the change from `[]` to `["v1"]`. Run again without
`--json` to confirm. This writes a new `site.json` and reuses the original
profile. An existing grant cannot be replaced this way. Drain active work,
stop the old service and load the new configuration. Confirm the fixed
revision on the saved draft, or fill in `reference_id` for each row in a
per-row Pack. Only per-row Packs can select multiple revisions. A named
revision that fails verification still blocks startup.

In `TestExecutionPacksReferences`, modified counters select `["v1"]` for
`sample-count` and `["v1", "v2"]` for `extra-count`. Each startup reads compatible
`v1` files in full once. Each Pack still checks contract, slots, formats and file identity.

## Share an offline image

For an Apptainer installation outside the system search path, set
`ApptainerPath` in the local SiteProfile to the absolute path of the
`apptainer` executable. Choose a dedicated directory controlled by the
site operator with no group or other write access. Use the resolved directory
path. Only the specified Apptainer is selected, even if
another installation exists. A direct launch uses the exact file. Keep `Program`
pointing at Nextflow for Nextflow sites. Leave `ApptainerPath` out for
a system installation. The server does not inherit your shell's search path.

If you set `ApptainerPath` for Nextflow, mounting the work volume with
`noexec` can block the private launcher for each attempt and cause
`RUNTIME_UNAVAILABLE`. If you remount the volume while the service is running,
restart the service to refresh the readiness display. A Run can fail before
Nextflow starts, so check its final status even after `200 queued`.

Restart after changing the site configuration. Give a changed execution
environment a new `Profile` and keep the previous one available for recovery.
If the configured program disappears, restore it before retrying.

Keep installed Apptainer images immutable. Packs can point to the same
approved SIF file. During one startup HelixWeave reads its contents once.
Each Pack must still match the file's identity, expected digest and its own
process mapping. Restarting or launching a task checks the image again.
Docker image inspection remains separate for each Pack.

## Find a revision for a new batch

Open **Inspect Pack → Compatible references**. Filter the loaded entries by
name or revision. If the ID is missing and more pages are available, use
**Load more** with the filter in place. **Copy** takes the exact revision of
an available entry. Filtering and copying leave your draft unchanged.

For a per-row reference, select the `reference_id` cell in **Input draft**
and use **Choose reference**. Pick an available revision to update only that
row. You can also paste the exact ID. Fixed references stay with the workflow.

The MCP
prompt `reuse_settings_replace_inputs` directs the assistant to look up exact
IDs within this workflow, follow later pages as needed and ask about unresolved
rows before proposing changes. Review the preview before accepting. This list
contains the revisions enabled for the workflow. It can be smaller than the
operator's import preview.

## Review a proposal from an external assistant

Open **Input draft → Import proposal** on the workflow you used. Choose a
UTF-8 JSON file or paste the text from `propose_intake_draft`. You can also
use just its `proposal` object. Omit Markdown fences. Choosing a file fills
the editable text box locally. It does not upload the file or save a draft.
**Preview changes** recomputes the changes locally. No assistant
connection is needed. Check the affected records and settings against your
intent. **Reject all** discards the proposal. **Apply all to draft** saves it
in one revision and leaves the run unstarted. If the draft changed, request
a new proposal against the current revision.

## Apply and verify

- For the [version switch](#switch-the-active-version), stop the old service
  and start the reviewed draft with `helixweave serve --config site-next.json`.
  Keep the original `site.json` and both Pack directories.
  From an authenticated CLI, run `helixweave pack list --json`.
  Expect both IDs and only 2.0.0 for `sample-count`. Check reference selections with
  `helixweave ref list sample-count --json` and `helixweave ref list extra-count --json`.
  For another page, pass `--cursor <next_cursor>` with the same workflow ID.
  In the workbench open **Compatible references** in the Pack details.
  MCP clients can pass the returned `listCompatibleReferenceProfiles.next_cursor`
  as `cursor` to `get_pack_contract` for the same workflow. Long labels can make
  pages shorter. The last page returns `complete=true` and `next_cursor=null`.
  If the lookup fails or a page with `complete=false` has a missing, invalid
  or repeated cursor, stop and ask about unresolved rows. Never guess a revision.
- Every configured Pack must load, including `RecoveryOnly` entries. Check
  directories, entrypoints, lock digests and reference compatibility. Duplicate
  locks, conflicting active IDs and unknown or repeated revisions block startup.
  Correct the entry or restore the last working configuration and restart.
- `SIGHUP` refreshes only `ReadOnlyPacks`, which cannot execute or recover Runs.
  Mixed edits or active ID conflicts preserve the previous catalog. Fix the file before retrying.
- After a lock change, draft owners can choose **Use current pack**, review inputs
  and issue a fresh snapshot. For incompatible forms, reactivate the original version.
- If the fixed reference changes, compare the saved and current revisions and
  choose **Use current reference** to keep the rows and settings. Only the draft
  owner can confirm the change. An Agent proposal cannot accept it.

## Recover an existing Run

Runs follow the snapshot's workflow ID and lock. Legacy snapshots without a
lock require a sealed plan matching the snapshot digest. If an old version is
unregistered, other workflows can still proceed.

If preflight or start returns HTTP `409 SNAPSHOT_STALE`, check `issues[].code`
for `REFERENCE_UNAVAILABLE` or `PACK_VERSION_UNAVAILABLE`. The same diagnostic
appears in the output of `run submit` (during preflight or start) and
`run start`, including with `--json`. The CLI keeps `ok: false`,
`error: "SNAPSHOT_STALE"` and exit code 4. If neither diagnostic is present,
check the snapshot or sealed plan first.

When `REFERENCE_UNAVAILABLE` is present, the workflow version is installed.
Ask the site administrator to restore the Run's original reference binding
in `ReferenceRevisions`, restart the service and retry the same Run.

When `PACK_VERSION_UNAVAILABLE` is present, restore the original Pack, profile
and settings under `ExecutionPacks` with `"RecoveryOnly": true`. Restart and
check `helixweave run get <run-id> --json`.

| State before restart | After restoring the original version |
| --- | --- |
| `created` | Retry preflight on the same Run. Repeating `run submit` with the original `--operation-key` and confirmed snapshot also starts the Run if preflight succeeds. |
| `validating` | Interrupted preflight waits for the version. A matching sealed plan restores `planned`. A missing or mismatched plan yields `failed`. |
| `planned` | Start the Run using its current revision. |

Authorized retries of the original create or start request return existing
receipts. Historical downloads remain tied to the Run and generation.

The [multi-workflow site](../architecture/workflow-library-and-configuration-spec.md)
has been tested with synthetic fixtures. Automatic installation and live
executor switching remain outside this release.

## A new session is briefly rejected

If even a fresh login returns HTTP 401, check whether the host clock moved
backwards. A session issued just before the change can appear to be in the
future. Inspect `timedatectl timesync-status` and recent time service logs
on Linux. On WSL2, also compare the guest clock with the Windows host.
Once the clock has caught up, try a read-only request with the same session.
Check the current run list before repeating a submission or any other write.
A persistent error still needs the normal account, session and access checks.
Keep the issue and expiry checks enabled.
