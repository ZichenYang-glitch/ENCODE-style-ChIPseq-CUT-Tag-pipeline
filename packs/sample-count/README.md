# Sample fragment count

This miniature Workflow Pack sums observed fragment counts from a two-column sample sheet. The fixture contains 8 fragments for sample A and 9 for sample B. The engine writes a TSV with the total, and the QC Hook reads it back as a count with the source artifact ID `counts`.

From the repository root, run

```sh
go build -o /tmp/helixweave ./cmd/helixweave
/tmp/helixweave pack compile packs/sample-count
/tmp/helixweave pack conformance packs/sample-count --json
```

Compile prints the Pack lock, form schema and public result dictionary. In a writable local copy, append `--write` to the compile command to create or replace `pack.lock.json` and `workbench.schema.json` together. Review both files before deployment. The [first Pack guide](../../docs/development/first-standard-pack.md) demonstrates this in a temporary directory.

Conformance checks the installed lock and form schema against the compiler's bytes. The positive case declares the engine sample sheet in `plan_files.samplesheet`. Conformance compares its bytes with the native rows rendered by the host, checks the exit status and exact output bytes of the content-addressed Python engine, and compares the results of all four Hooks to the fixture. Each Hook runs twice, once over standard streams and once using private request and response files.

Full conformance requires at least one passing engine case with extraction and QC evidence. Use `--inputs-only` with a separate directory of input fixtures to check intake and planning alone. That mode cannot qualify publication.

The `local-fixture` site uses Linux amd64, a rootless OCI runtime (crun or runc), user namespaces, Landlock and the distribution Python 3 interpreter. The engine receives its sheet on stdin and emits the table on stdout. The Pack and fixture directories are read-only throughout the run.
