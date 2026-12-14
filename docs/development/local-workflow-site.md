# Manage local Workflow Pack versions

Keep the default Pack at the top level of the JSON passed to
`helixweave serve --config site.json`. Single-Pack sites can omit `ExecutionPacks`.
**Restart `serve` after changing execution settings or references.**

## Switch the active version

Keep one active version per workflow ID. Move the old settings to a
`RecoveryOnly` entry for existing Runs. This fragment activates two
[test counters](../../cmd/helixweave/execution_packs_test.go) without Hooks
and retains `sample-count` 1.0.0. Replace the placeholders in your site JSON.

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

Declare one `Reference` or a `References` array at site level. Select by unique
`Version`. **List revisions explicitly when moving the default to `RecoveryOnly`.**

| `ReferenceRevisions` | Default | Each `ExecutionPacks` entry |
| --- | --- | --- |
| Omitted or `null` | All site revisions | None |
| `[]` | None | None |
| `["v1"]` | Only `v1` | Only `v1` |

The counters above accept no references. A Pack declaring a reference needs
at least one revision. Multiple revisions require per-row `reference_id`.
In `TestExecutionPacksReferences`, modified counters select `["v1"]` for
`sample-count` and `["v1", "v2"]` for `extra-count`. Each startup reads compatible
`v1` files in full once. Each Pack still checks contract, slots, formats and file identity.

## Apply and verify

- Restart and run `helixweave pack list --json` with an authenticated CLI.
  Expect both IDs and only 2.0.0 for `sample-count`. Check selections with
  `helixweave ref list sample-count --json` and `helixweave ref list extra-count --json`.
- If startup fails, check for duplicate locks, conflicting IDs, wrong locks or
  entrypoints, and unknown, repeated or incompatible revisions. Correct the
  entry or restore the last working configuration and restart.
- `SIGHUP` refreshes only `ReadOnlyPacks`, which cannot execute or recover Runs.
  Mixed edits or active ID conflicts preserve the previous catalog. Fix the file before retrying.
- After a lock change, draft owners can choose **Use current pack**, review inputs
  and issue a fresh snapshot. For incompatible forms, reactivate the original version.

## Recover an existing Run

Runs follow the snapshot's workflow ID and lock. Legacy snapshots without a
lock require a sealed plan matching the snapshot digest.

1. For `409 SNAPSHOT_STALE` on preflight or start, check `issues` for
   `PACK_VERSION_UNAVAILABLE`. If present, restore the original Pack, profile
   and settings under `ExecutionPacks` with `RecoveryOnly` set to `true`.
2. Restart and recheck the Run. Interrupted preflight waits in `validating`
   while the version is absent. Other workflows can proceed. After restoration,
   a matching sealed plan returns the Run to `planned`. Start it using the current
   Run revision. A missing or mismatched plan yields `failed`.

Authorized retries of the original create or start request return existing
receipts. Historical downloads remain tied to the Run and generation.

[Site behavior at de757ea0](../architecture/workflow-library-and-configuration-spec.md)
was tested only with synthetic fixtures. Automatic installation, live executor
switching and reuse of image checks across Packs are unavailable in this version.
