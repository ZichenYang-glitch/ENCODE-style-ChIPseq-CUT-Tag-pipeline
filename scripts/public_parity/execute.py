"""Invoke the public CLI and an independent native engine in fresh directories."""

import csv
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import time
from uuid import uuid4

from .compare import Invalid
from .manifest import MANIFEST, ROOT, checksum
from .prepare import dump


def command_json(argv, env):
    result = subprocess.run(argv, env=env, capture_output=True, text=True)
    if result.returncode:
        try:
            codes = [issue["code"] for issue in json.loads(result.stdout)["issues"]]
        except (ValueError, KeyError, TypeError):
            codes = []
        safe = [
            c for c in codes if isinstance(c, str) and re.fullmatch("[A-Z0-9_]+", c)
        ]
        raise Invalid(
            f"{argv[0]} {argv[1]} exited {result.returncode} " + ",".join(safe)
        )
    return json.loads(result.stdout)


def native_bulk(case, work, platform, env, manifest):
    native = work / "native"
    runtime = Path(env["HELIXWEAVE_BULK_RNASEQ_RUNTIME_ROOT"])
    identity = json.loads(
        (
            ROOT
            / "src/encode_pipeline/contracts/nfcore_rnaseq/runtime-identity-3.26.0.json"
        ).read_text()
    )
    if (
        checksum(runtime / "containers/availability-lock.json")
        != manifest["availability_lock_sha256"]
    ):
        raise Invalid("container availability lock mismatch")
    if (
        json.loads((platform / "config/execution-identity.json").read_text())[
            "execution_mode"
        ]
        != "standard-v1"
    ):
        raise Invalid("unexpected platform execution mode")
    refs = json.loads((native / "config/references.json").read_text())
    params = {
        **case["native_params"],
        **refs,
        "monochrome_logs": True,
        "trace_report_suffix": "helixweave",
        "custom_config_base": "",
        "validate_params": True,
    }

    def runtime_params(root):
        return {
            **params,
            "igenomes_base": str(root / "config"),
            "input": str(root / "config/samplesheet.csv"),
            "outdir": str(root / "results"),
            "pipelines_testdata_base_path": str(root / "config"),
        }

    if runtime_params(platform) != json.loads(
        (platform / "config/params.json").read_text()
    ):
        raise Invalid("platform parameters differ from registered science")
    with (
        (platform / "config/samplesheet.csv").open() as a,
        (native / "config/samplesheet.csv").open() as b,
    ):
        if list(csv.DictReader(a)) != list(csv.DictReader(b)):
            raise Invalid("engine sample sheets differ")
    dump(native / "config/params.json", runtime_params(native))
    config = platform / "config/platform.nextflow.config"
    limits = case["resources"]
    lines = {line.strip() for line in config.read_text().splitlines()}
    if not {
        f"cpus: {limits['cpus']},",
        f"memory: '{limits['memory']}',",
        f"time: '{limits['time']}'",
    }.issubset(lines):
        raise Invalid("platform resource limits differ")
    for subdir in ("reports", "engine/launch", "engine/nxf-home", "engine/tmp"):
        (native / subdir).mkdir(parents=True)
    java = runtime / identity["jdk"]["default_tree_relative_path"]
    source = runtime / identity["source"]["default_relative_path"]
    executable = runtime / identity["nextflow"]["default_relative_path"]
    native_env = {
        **env,
        "HOME": str(native),
        "NXF_HOME": str(native / "engine/nxf-home"),
        "NXF_PLUGINS_DIR": str(runtime / "plugins"),
        "NXF_OFFLINE": "true",
        "NXF_DISABLE_CHECK_LATEST": "true",
        "NXF_TEMP": str(native / "engine/tmp"),
        "NXF_JAVA_HOME": str(java),
        "JAVA_HOME": str(java),
        "JAVA_CMD": str(java / "bin/java"),
        "NXF_OPTS": "",
        "PATH": f"{java}/bin:/usr/bin:/bin",
    }
    return (
        [
            "unshare",
            "--user",
            "--map-current-user",
            "--net",
            "--",
            executable,
            "-C",
            config,
            "run",
            source,
            "-offline",
            "-params-file",
            native / "config/params.json",
            "-work-dir",
            native / "engine/work",
        ],
        native / "engine/launch",
        native_env,
    )


def native_chip(case, work, platform, env):
    import yaml
    from encode_pipeline.config.validate import validate_config
    from encode_pipeline.errors import ValidationError
    from encode_pipeline.samples.load import load_and_validate_samples

    def effective(root):
        raw = yaml.safe_load((root / "config/config.yaml").read_text())
        if raw["samples"] != "config/samples.tsv":
            raise Invalid("unexpected ChIP-seq sample sheet")
        sample_path = str(root / raw["samples"])
        config = validate_config({**raw, "samples": sample_path})
        config.pop("samples")
        rows = load_and_validate_samples(
            sample_path, use_control=True, chipseq_idr_enabled=True
        )
        return config, rows

    try:
        if effective(platform) != effective(work / "native"):
            raise Invalid("ChIP-seq engine inputs differ")
    except ValidationError:
        raise Invalid("ChIP-seq engine inputs failed validation") from None
    runner = Path(env["HELIXWEAVE_ENCODE_RUNNER_ROOT"])
    source = Path(env["HELIXWEAVE_ENCODE_RUNTIME_ROOT"])
    prefix = Path(env["HELIXWEAVE_ENCODE_CONDA_PREFIX"])
    native = work / "native"
    mamba = runner.parent / "mamba-root"
    argv = [
        runner / "bin/snakemake",
        "--snakefile",
        source / "workflow/Snakefile",
        "--directory",
        native,
        "--configfile",
        native / "config/config.yaml",
        "--cores",
        str(case["resources"]["cpus"]),
        "--use-conda",
        "--conda-prefix",
        prefix,
        "--conda-base-path",
        mamba,
        "--conda-frontend",
        "conda",
    ]
    return (
        argv,
        native,
        {
            **env,
            "PATH": f"{runner}/bin:/usr/sbin:/usr/bin:/sbin:/bin",
            "CONDA_EXE": str(runner / "bin/conda"),
            "MAMBA_ROOT_PREFIX": str(mamba),
            "HOME": str(native),
        },
    )


def required_env(key):
    if not os.environ.get(key):
        raise Invalid(f"missing deployment coordinate {key}")
    return os.environ[key]


def execute(case, work, manifest, arms):
    # mkdir is exclusive, including across simultaneous invocations or retries.
    (work / "execution").mkdir()
    limits = case["resources"]
    seconds = int(limits["time"].split(".")[0]) * 3600
    url = "sqlite:///" + str(work / "execution/parity.db")
    ws = work / "execution/workspaces"
    env = {
        **os.environ,
        "ENCODE_PIPELINE_DATABASE_URL": url,
        "ENCODE_PIPELINE_WORKSPACE_ROOT": str(ws),
        "ENCODE_PIPELINE_REFERENCE_PROFILE_CONFIG": str(work / "reference.json"),
        "ENCODE_PIPELINE_QUEUE_NAME": "parity-" + uuid4().hex,
        "ENCODE_PIPELINE_JOB_TIMEOUT_SECONDS": str(seconds),
        "ENCODE_PIPELINE_REDIS_URL": required_env("ENCODE_PIPELINE_REDIS_URL"),
    }
    wrapper = []
    if case["workflow"] == "bulk-rnaseq":
        runtime = Path(required_env("HELIXWEAVE_BULK_RNASEQ_RUNTIME_ROOT"))
        if (
            checksum(runtime / "containers/availability-lock.json")
            != manifest["availability_lock_sha256"]
        ):
            raise Invalid("container lock mismatch")
        for key, value in limits.items():
            env["HELIXWEAVE_BULK_RNASEQ_LOCAL_RESOURCE_LIMIT_" + key.upper()] = str(
                value
            )
    else:
        for key in (
            "HELIXWEAVE_ENCODE_RUNNER_ROOT",
            "HELIXWEAVE_ENCODE_RUNTIME_ROOT",
            "HELIXWEAVE_ENCODE_CONDA_PREFIX",
        ):
            required_env(key)
        wrapper = [
            "prlimit",
            "--as=" + str(int(limits["memory"].split(".")[0]) * 1024**3),
            "--",
        ]
        source = Path(env["HELIXWEAVE_ENCODE_RUNTIME_ROOT"])
        entries = json.loads((source / "package-index.json").read_text())[
            "environments"
        ]
        deployed = {entry["lock_path"]: entry["lock_sha256"] for entry in entries}
        if not {
            "workflow/envs/" + name + ".lock"
            for name in ("runner", "align", "macs3", "idr")
        }.issubset(deployed) or any(
            manifest["locks"].get(path) != sha for path, sha in deployed.items()
        ):
            raise Invalid("deployed Conda lock mismatch")
    subprocess.run(
        [
            sys.executable,
            "-c",
            "from encode_pipeline.persistence.runtime import open_run_persistence; open_run_persistence().close()",
        ],
        env=env,
        check=True,
    )
    admin = [
        "helixweave",
        "admin",
        "--database-url",
        url,
        "--reference-profile-config",
        work / "reference.json",
        "reference-profile",
    ]
    revision = command_json(
        [
            *admin,
            "register",
            "--safe-key",
            "public-parity",
            "--display-name",
            "Public parity",
            "--organism",
            "Homo sapiens",
            "--assembly",
            "GRCh38",
            "--config-key",
            "public-parity",
        ],
        env,
    )
    command_json(
        [
            *admin,
            "enable",
            revision["profile_id"],
            "--revision-id",
            revision["revision_id"],
        ],
        env,
    )
    with (work / "execution/worker.log").open("w") as log:
        worker = subprocess.Popen(
            [*wrapper, sys.executable, "-m", "encode_pipeline.workers.cli"],
            env=env,
            stdout=log,
            stderr=subprocess.STDOUT,
        )
        start = time.monotonic()
        try:
            arms["platform"] = {"status": "attempted"}
            validation = command_json(
                [
                    "helixweave",
                    "validate",
                    "--workflow",
                    case["workflow"],
                    "--config",
                    work / "config.json",
                    "--samples",
                    work / "samples.json",
                    "--options",
                    work / "options.json",
                    "--reference-profile-revision-id",
                    revision["revision_id"],
                    "--json",
                ],
                env,
            )
            if (
                not validation["ok"]
                or not validation["snapshot_id"]
                or worker.poll() is not None
            ):
                raise Invalid("executable snapshot or worker unavailable")
            run = command_json(
                [
                    "timeout",
                    "--kill-after=60",
                    str(seconds),
                    "helixweave",
                    "run",
                    "--wait",
                    "--snapshot",
                    validation["snapshot_id"],
                    "--json",
                ],
                env,
            )
            if (
                not run["ok"]
                or run["status"] != "succeeded"
                or not re.fullmatch(r"[\w-]+", run["run_id"])
            ):
                raise Invalid("platform run failed")
            platform = ws / run["run_id"]
            arms["platform"] = {
                "status": "succeeded",
                "seconds": time.monotonic() - start,
                "run_id": run["run_id"],
            }
        finally:
            worker.terminate()
            worker.wait()
    if case["workflow"] == "bulk-rnaseq":
        argv, cwd, native_env = native_bulk(case, work, platform, env, manifest)
    else:
        argv, cwd, native_env = native_chip(case, work, platform, env)
    arms["native"] = {"status": "attempted"}
    start = time.monotonic()
    with (work / "execution/native.log").open("w") as log:
        subprocess.run(
            ["timeout", "--kill-after=60", str(seconds), *wrapper, *argv],
            cwd=cwd,
            env=native_env,
            check=True,
            stdout=log,
            stderr=subprocess.STDOUT,
        )
    arms["native"] = {"status": "succeeded", "seconds": time.monotonic() - start}
    receipt = {
        "manifest_sha256": checksum(MANIFEST),
        "arms": arms,
        "workflow": case["workflow"],
    }
    dump(work / "execution/completed.json", receipt)
