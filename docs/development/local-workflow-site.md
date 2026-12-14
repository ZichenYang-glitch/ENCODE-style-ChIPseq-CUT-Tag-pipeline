# Manage local Workflow Pack versions

Keep the default Pack at the top level of `site.json` and add other Packs or versions
under `ExecutionPacks`. Single-Pack sites can omit the array.
**Restart `serve` after changing execution settings or references.**

## Switch the active version

Only one version per workflow ID can accept new Runs. This example switches
`sample-count` to 2.0.0, keeps 1.0.0 for recovery and adds `extra-count`.
Both [test counters](../../cmd/helixweave/execution_packs_test.go) run without
Hooks. Replace the placeholders and keep the rest of your site settings.

```json
{
  "PackDir": "<sample-count-2>", "PackLockSHA256": "<sample-count-2-lock>",
  "SiteProfile": "<sample-count-2-profile>",
  "ExecutionPacks": [
    {
      "PackDir": "<extra-count>", "PackLockSHA256": "<extra-count-lock>",
      "SiteProfile": "<extra-count-profile>",
      "PlanFiles": {"samplesheet": "plan/samples.tsv", "parameters": "plan/params.json"}
    },
    {
      "PackDir": "<sample-count-1>", "PackLockSHA256": "<sample-count-1-lock>",
      "SiteProfile": "<sample-count-1-profile>", "RecoveryOnly": true
    }
  ]
}
```

Keep each version in a separate directory. The ID comes from `workflow.yaml`.
Set `PackLockSHA256` to the lowercase hex SHA-256 of the approved `pack.lock.json`.
`SiteProfile` names a JSON file whose absolute `Entry` points to that Pack's
entrypoint. Configure `Hooks`, `PlanFiles`, `EngineParams` and `Outputs` per
version. Additional Packs inherit none of these settings.

## Share reference revisions

Define site revisions in `Reference` (one) or `References` (an array).
Select by unique `Version`. **List the original revisions explicitly when
moving the default Pack to `RecoveryOnly`.**

| `ReferenceRevisions` | Default | Each `ExecutionPacks` entry |
| --- | --- | --- |
| Omitted or `null` | All site revisions | None |
| `[]` | None | None |
| `["v1"]` | Only `v1` | Only `v1` |

The counters above accept no references. If the site declares any, set
`"ReferenceRevisions": []` on the default counter. A Pack declaring a reference
needs at least one revision. Multiple revisions require per-row `reference_id`.

In `TestExecutionPacksReferences`, modified counters select `["v1"]` for
`sample-count` and `["v1", "v2"]` for `extra-count`. Each startup reads compatible
`v1` files in full once. Each Pack still checks contract, slots, formats and file identity.

## Share an offline image

Keep installed Apptainer images immutable. Packs can point to the same
approved SIF file. During one startup HelixWeave reads its contents once.
Each Pack must still match the file's identity, expected digest and its own
process mapping. Restarting or launching a task checks the image again.
Docker image inspection remains separate for each Pack.

## Apply and verify

- Restart with `helixweave serve --config site.json`. From an authenticated CLI,
  run `helixweave pack list --json`. Expect both IDs and only 2.0.0 for
  `sample-count`. Check reference selections with
  `helixweave ref list sample-count --json` and `helixweave ref list extra-count --json`.
  For another page, pass `--cursor <next_cursor>` with the same workflow ID.
  In the workbench open **Compatible references** in the Pack details.
  MCP clients can pass the returned `listCompatibleReferenceProfiles.next_cursor`
  as `cursor` to `get_pack_contract` for the same workflow. Long labels can make
  pages shorter. Follow `next_cursor` until it is absent.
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

If preflight or start returns `409 SNAPSHOT_STALE`, check the HTTP response's
`issues` for `PACK_VERSION_UNAVAILABLE`. The CLI reports only the top-level
code. Restore the missing Pack with its original profile and settings under
`ExecutionPacks` with `"RecoveryOnly": true`. Restart and check
`helixweave run get <run-id> --json`.

| State before restart | After restoring the original version |
| --- | --- |
| `created` | Retry preflight on the same Run. |
| `validating` | Interrupted preflight waits for the version. A matching sealed plan restores `planned`. A missing or mismatched plan yields `failed`. |
| `planned` | Start the Run using its current revision. |

Authorized retries of the original create or start request return existing
receipts. Historical downloads remain tied to the Run and generation.

The [multi-workflow site](../architecture/workflow-library-and-configuration-spec.md)
has been tested with synthetic fixtures. Automatic installation and live
executor switching remain outside this release.
