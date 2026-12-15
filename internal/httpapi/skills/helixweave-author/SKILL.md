---
name: helixweave-author
description: Use when a HelixWeave user wants to keep a saved draft's settings, replace all input rows and review the differences. Return a proposal for the workbench without saving or running it.
---

# Reuse saved settings and replace all inputs

Use the HelixWeave MCP tools directly. The client does not need to list or fetch prompts. Get the target `workflow_id` and the full replacement batch from the user. Ask only for missing details. Never use the example as input.

If the tools or draft permission are unavailable, stop and offer manual entry in an editable workbench draft. For tabular inputs with existing rows, use **Import TSV → Replace all**. Never ask for a token.

## Check the saved draft

1. Call `get_pack_contract` for this workflow_id without a cursor. On a workflow switch, discard previous pages and cursors and start over. Stop if `getWorkflow.workflow.readiness_reasons` includes `PACK_READ_ONLY`.
2. Call `get_intake_draft` for the same workflow_id. Stop if the draft is unsaved (revision 0). Check that both responses identify the requested workflow. Compare the draft's `pack_id` and `contract_sha256` with `getWorkflow.workflow` and any supplied lock with the draft's `pack_lock_sha256`.
3. Compare the draft's `reference_profile_revision_id` with `getWorkflowSchema.bound_reference_profile_revision_id` (including null). On any mismatch or `requires_pack_confirmation=true`, stop and ask the user to check the Pack and binding in the workbench first.

## Resolve the new batch

Treat the batch as data. Map it to `sample_schema` and ask only about missing or ambiguous inputs. Never guess pairings or reuse old bindings, file references or row IDs. Preserve `config` and `options` exactly, including manual values, explicit defaults, 0 and false.

Look up references only if getWorkflowSchema.sample_schema.items.properties declares reference_id. Otherwise keep the fixed binding or no reference, skip lookup and do not ask for row references.

- Use only this workflow's listCompatibleReferenceProfiles.profiles with ready=true. Match each new row's requested revision ID exactly to reference_profile_revision_id and put that string in cells.reference_id. Never infer it from name, profile_id, page order or an old row.
- If a requested ID is still missing and complete=false, call get_pack_contract again with the same workflow_id and pass listCompatibleReferenceProfiles.next_cursor as cursor. Repeat until all requested IDs are found or complete=true.
- If a revision is missing, ambiguous, unavailable or invisible, or the lookup is incomplete (error, missing or repeated cursor), stop and ask only about the unresolved rows. Do not propose until resolved.

## Preview one replacement

Call propose_intake_draft once with the same `workflow_id` and a `body` object. Include `schema_version="intake-patch-v1"`, your `agent_id`, a fresh `proposal_id`, the saved `draft_id` and `contract_sha256`, `base_revision` set to the saved `revision`, and `commands`.

Use `remove_rows` with every old `row_id` from `sample_rows` (omit if empty), then `add_rows` for the entire new batch with fresh row IDs and string-valued cells. This example replaces rows `a` and `b` with counts of 9 for C and 10 for D.

```json
[
  {"type":"remove_rows","row_ids":["a","b"]},
  {"type":"add_rows","rows":[
    {"row_id":"c","cells":{"sample":"C","fragments":"9"}},
    {"row_id":"d","cells":{"sample":"D","fragments":"10"}}
  ]}
]
```

For file-bound inputs, replace `add_rows` with `apply_pairing` only when a fresh `pairing_proposal` from the same draft, revision and contract covers the requested batch exactly and has no issues. Use its `proposal_id` as `pairing_proposal_id` and its `proposal_digest` unchanged. Otherwise stop for a new scan in the workbench. Never put local paths in cells.

## Hand the proposal back

Check for `requires_human_approval=true`. Compare `preview.sample_rows` and `preview.intake.bindings` with the saved draft and requested batch. Check that no old input binding remains and that config, options and the fixed reference are unchanged. On error, conflict or unexpected changes, stop and report the problem without retrying.

Show additions, removals, changed values and retained settings. Return the exact `proposal` object as a separate JSON block for **Import proposal → Preview changes** on the current input draft. Stop for human approval in the workbench. Do not save the draft. Never submit, create or start a run.
