## Sample QC in Results

Place an optional `workbench.qc.json` beside a Pack's `pack.lock.json` at
workbench build time. For an unchanged, read-only Pack, the same declaration
can live in `frontend/pack-views/<pack-directory>.json`. The Pack-local file
takes precedence. Rebuild the workbench and embed its distribution as usual.

[The Hi-TrAC example](hitrac-preprocess.json) selects an existing public
run-level TSV by `source_role` and `format_profile`. Use dictionary column
names in `summary` and `groups`, in display order. Units, integer-bound
headings and measured count bindings come from the locked dictionary.
One view applies to generations sharing its exact result contract digest.
Unrecognized contracts keep the ordinary QC and file list.

This first view supports blank-index TSVs with fixed sample witnesses.
For each `record_count_role`, the sealed artifact ID is
`<role>.<execution_token>` and `scope.id` is the original sample ID.
The browser joins those pairs across the complete inventory without
downloading any witness files. Summary counts come from `qc-metrics`.
Expand a sample to see the workflow's original cells, including blanks
shown as “Missing”. If the join fails, use **Download original** to
retrieve the authorized source for the selected generation.

Run the embedded Chromium check from `frontend` with
`HELIXWEAVE_BINARY` pointing to the rebuilt executable.

```sh
npm exec --offline -- playwright test -c playwright.go.config.ts quality.spec.ts
```
