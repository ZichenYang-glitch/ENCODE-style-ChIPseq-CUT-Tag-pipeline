
# Appended only to a temporary copy. No fixture producer in the shipped rules.
rule synthetic_native:
    input: "plan/samples.tsv"
    output: manifest, list(reports.values())
    run:
        import os
        import sys
        sys.dont_write_bytecode = True
        if native_checkout:
            os.environ["ENCODE_PIPELINE_REPO_ROOT"] = native_checkout
        sys.path.insert(0, fixture_dir)
        from test_native import synthetic_native
        synthetic_native(config, input[0], manifest, reports, fault)


if fault == "private":
    rule extra:
        input: rules.deliver_organelle_qc.output, manifest
        output: "results/multiqc/result_manifest.tsv"
        default_target: True
        shell: "cp -- {manifest:q} {output:q}"


if fault == "residual":
    rule unrelated:
        output: touch("native/unrelated")
        default_target: True
        shell: "true"


onsuccess:
    if fault in ("residual", "stale"):
        dest = Path("results/qc/s000001.mito_fraction.tsv")
        dest.parent.mkdir(parents=True, exist_ok=True)
        # A previous attempt is no longer a sibling. Exercise the protected
        # write independently so a missing source cannot mask an overwrite.
        dest.write_bytes((Path("..") / dest).read_bytes() if fault == "residual" else b"stale\n")
