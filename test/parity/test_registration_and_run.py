import gzip
import hashlib
import io
import json
import subprocess
from pathlib import Path

import pytest

from scripts.public_parity import __main__ as cli, execute, manifest, prepare
from scripts.public_parity.compare import Invalid
from .helpers import make_outputs, put


@pytest.mark.parametrize(
    ("mutate", "value"),
    [
        ("schema_version", 2),
        ("thresholds", {}),
        ("locks", {"missing": "a" * 64}),
        ("bulk_images", {}),
    ],
)
def test_registration_rejects(tmp_path, monkeypatch, mutate, value):
    doc = manifest.registration()
    doc[mutate] = value
    path = tmp_path / "manifest"
    prepare.dump(path, doc)
    monkeypatch.setattr(manifest, "MANIFEST", path)
    with pytest.raises((Invalid, FileNotFoundError)):
        manifest.registration()


@pytest.mark.parametrize(
    "problem", ["digest", "no_gtf", "negative_cpu", "mode", "samples"]
)
def test_invalid_case(problem):
    case = manifest.registration()["datasets"]["GSE52778"]
    if problem == "digest":
        case["inputs"][0]["md5"] = "pending"
    elif problem == "no_gtf":
        case["inputs"] = [a for a in case["inputs"] if a["role"] != "gtf"]
    elif problem == "negative_cpu":
        case["resources"]["cpus"] = -1
    elif problem == "samples":
        case["samples"].pop()
    else:
        case["parameters"]["execution_mode"] = "rapid-quant-v1"
    with pytest.raises(Invalid):
        manifest.validate_case("GSE52778", case)


def test_stage_verify_and_retry(tmp_path, monkeypatch):
    content = b"verified public fixture\n"
    asset = {
        "name": "input.tsv",
        "url": "https://example.test/input",
        "git_blob_sha1": hashlib.sha1(
            f"blob {len(content)}\0".encode() + content
        ).hexdigest(),
    }
    responses = iter([b"truncated", content])
    monkeypatch.setattr(
        manifest, "urlopen", lambda *a, **kw: io.BytesIO(next(responses))
    )
    with pytest.raises(Invalid, match="checksum"):
        manifest.stage(asset, tmp_path)
    assert not list(tmp_path.iterdir())
    path = manifest.stage(asset, tmp_path)
    assert manifest.stage(asset, tmp_path) == path
    path.write_bytes(b"corrupt")
    with pytest.raises(Invalid, match="checksum"):
        manifest.stage(asset, tmp_path)


def test_test_profile_fail_closed(tmp_path, monkeypatch):
    case = manifest.registration()["datasets"]["nfcore-test"]
    for asset in case["inputs"]:
        if asset["role"] in {"profile", "fasta", "gtf"}:
            path = put(tmp_path / asset["name"], asset["role"])
            if asset["role"] == "profile":
                case["parameters"]["test_config_sha256"] = manifest.checksum(path)
    monkeypatch.setattr(prepare, "stage", lambda a, c: c / a["name"])
    with pytest.raises(Invalid, match="skip_bbsplit=false"):
        prepare.official_profile(case, tmp_path)


@pytest.mark.parametrize("dataset", ["ENCSR000DRZ", "GSE52778"])
def test_prepare_run_recompare(tmp_path, monkeypatch, dataset):
    # Substitute only external science/execution in this test. Exercise the CLI,
    # input staging, private profile, native input generation, receipts and reports.
    monkeypatch.chdir(tmp_path)
    reg = manifest.registration()
    case = reg["datasets"][dataset]
    cache = tmp_path / "cache"
    cache.mkdir()
    work = tmp_path / "work"
    for a in case["inputs"]:
        if a["role"] == "blacklist":
            a["url"] = "https://example.test/blacklist"
            a["sha256"] = manifest.checksum(put(cache / a["name"], "chr1\t0\t1\n"))
            continue
        content = b">chr1\nAAAAAAAAAA\n" if a["role"] == "fasta" else a["role"].encode()
        body = gzip.compress(content)
        (cache / a["name"]).write_bytes(body)
        a["md5"] = hashlib.md5(body).hexdigest()
    monkeypatch.setattr(cli, "registration", lambda: reg)

    def run_tool(argv):
        if argv[0] == "bowtie2-build":
            for suf in (
                ".1.bt2",
                ".2.bt2",
                ".3.bt2",
                ".4.bt2",
                ".rev.1.bt2",
                ".rev.2.bt2",
            ):
                put(Path(str(argv[-1]) + suf), "index")
        elif argv[0] == "samtools":
            put(Path(str(argv[-1]) + ".fai"), "chr1\t10\t0\t10\t11\n")
        else:
            assert "--pull=never" in argv and "--network=none" in argv
            put(argv[argv.index("-w") + 1], ">transcript\nA\n")

    monkeypatch.setattr(prepare, "run_tool", run_tool)
    args = [
        dataset,
        "--cache",
        str(cache),
        "--work",
        str(work),
        "--report",
        str(tmp_path / "report"),
    ]
    assert cli.main(["prepare", *args]) == 0
    monkeypatch.setenv("ENCODE_PIPELINE_REDIS_URL", "redis://localhost:6379")
    runtime = tmp_path / "runtime"
    if dataset == "GSE52778":
        lock = put(runtime / "containers/availability-lock.json", "fixture")
        reg["availability_lock_sha256"] = manifest.checksum(lock)
        monkeypatch.setenv("HELIXWEAVE_BULK_RNASEQ_RUNTIME_ROOT", str(runtime))
    else:
        for key, directory in [
            ("RUNNER_ROOT", runtime / "runner"),
            ("RUNTIME_ROOT", runtime),
            ("CONDA_PREFIX", runtime / "conda-envs"),
        ]:
            monkeypatch.setenv("HELIXWEAVE_ENCODE_" + key, str(directory))
        runtime.mkdir(parents=True)
        prepare.dump(
            runtime / "package-index.json",
            {
                "environments": [
                    {"lock_path": k, "lock_sha256": v}
                    for k, v in reg["locks"].items()
                    if k.startswith("workflow/")
                ]
            },
        )
    calls = []

    def fake_command(argv, **kwargs):
        calls.append([str(a) for a in argv])
        data = {}
        if "register" in argv:
            data = {"profile_id": "refp_id", "revision_id": "refpr_id"}
        elif "validate" in argv:
            data = {"ok": True, "snapshot_id": "vsnap_public"}
        elif "--wait" in argv:
            assert "--snapshot" in argv and "vsnap_public" in argv
            data = {"ok": True, "status": "succeeded", "run_id": "run_one"}
            platform = work / "execution/workspaces/run_one"
            make_outputs(platform / "results", case)
            if dataset == "ENCSR000DRZ":
                from encode_pipeline.adapters.encode import EncodeStyleWorkflowAdapter
                from encode_pipeline.platform.adapters import WorkflowInputs

                inputs = WorkflowInputs(
                    config=json.loads((work / "config.json").read_text()),
                    samples=json.loads((work / "samples.json").read_text()),
                    options=json.loads((work / "options.json").read_text()),
                )
                private = json.loads((work / "reference.json").read_text())
                payload = private["profiles"]["public-parity"]["bindings"][
                    case["workflow"]
                ]
                bound = EncodeStyleWorkflowAdapter().bind_reference_profile(
                    inputs, payload
                )
                assert bound.is_success, [i.code for i in bound.issues]
                plan = bound.value.adapter.plan_workspace(bound.value.inputs, platform)
                assert plan.is_success, [i.code for i in plan.issues]
                for rel, content in plan.value.files:
                    target = platform / rel
                    target.parent.mkdir(parents=True, exist_ok=True)
                    target.write_bytes(content)
            if dataset == "GSE52778":
                refs = json.loads((work / "native/config/references.json").read_text())
                cfg = platform / "config"
                cfg.mkdir()
                (cfg / "samplesheet.csv").write_bytes(
                    (work / "native/config/samplesheet.csv").read_bytes()
                )
                prepare.dump(
                    cfg / "params.json",
                    {
                        **case["native_params"],
                        **refs,
                        "input": str(cfg / "samplesheet.csv"),
                        "outdir": str(platform / "results"),
                        "custom_config_base": "",
                        "igenomes_base": str(cfg),
                        "pipelines_testdata_base_path": str(cfg),
                        "monochrome_logs": True,
                        "validate_params": True,
                        "trace_report_suffix": "helixweave",
                    },
                )
                prepare.dump(
                    cfg / "execution-identity.json", {"execution_mode": "standard-v1"}
                )
                put(
                    cfg / "platform.nextflow.config",
                    "cpus: 12,\nmemory: '64.GB',\ntime: '12.h'\n",
                )
        elif "timeout" in argv:
            assert any(
                Path(str(a)).name in {"snakemake", "nextflow-25.04.3-dist"}
                for a in argv
            )
            assert "rapid_quant" not in argv
            make_outputs(work / "native/results", case)
        return subprocess.CompletedProcess(argv, 0, json.dumps(data))

    class Worker:
        def poll(self):
            return None

        def terminate(self):
            pass

        def wait(self):
            return 0

    monkeypatch.setattr(execute.subprocess, "Popen", lambda *a, **kw: Worker())
    monkeypatch.setattr(execute.subprocess, "run", fake_command)
    assert cli.main(["run", *args]) == 0, (tmp_path / "report/report.json").read_text()
    assert any("validate" in argv for argv in calls) and any(
        "--wait" in argv for argv in calls
    )
    assert cli.main(["compare", *args]) == 0
    (work / "samples.json").write_text("[]")
    assert cli.main(["compare", *args]) == 1


def test_failed_process_redaction(monkeypatch):
    def failed(argv, **kw):
        return subprocess.CompletedProcess(
            argv,
            1,
            '{"issues":[{"code":"WORKFLOW_UNAVAILABLE"},{"code":"/private/host"}]}',
        )

    monkeypatch.setattr(execute.subprocess, "run", failed)
    with pytest.raises(Invalid, match="WORKFLOW_UNAVAILABLE") as exc:
        execute.command_json(["helixweave", "validate"], {})
    assert "/private" not in str(exc.value)
