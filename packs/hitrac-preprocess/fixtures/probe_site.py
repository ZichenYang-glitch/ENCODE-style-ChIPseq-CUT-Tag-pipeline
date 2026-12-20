"""Exercise only the local Hi-TrAC handoff, with synthetic call receipts."""

import gzip
import hashlib
import http.cookiejar
import json
from pathlib import Path
import secrets
import shutil
import subprocess
import sys
import tempfile
import time
import urllib.error
import urllib.request

from check_results import HERE, require

SOURCE = HERE.parent
SAMPLES = ["A B", "A B "]
CONFIG = {"mapq": 23, "p": 4}
WORKFLOW = "workflows/hitrac-preprocess/"
PIN = "1757c6f6c8e7ea405378d51fdef4ec90f8b07cea62eff2886d259d00ab82781d"

# Each marker names its mate and the number of synthetic rows to emit.
# The fake entry never reads a fixture output or invokes any scientific tool.
RECORDER = r'''
import gzip, json, sys
from pathlib import Path

args = dict(zip(sys.argv[1::2], sys.argv[2::2]))
reads, out = Path(args["-fqd"]), Path(args["-o"])
pairs = {}
rows = []
for r1 in sorted(reads.glob("*_R1.fastq.gz"), reverse=True):
    token = r1.name.split("_")[0]
    pair = [r1.read_text(), (reads / (token + "_R2.fastq.gz")).read_text()]
    pairs[token] = pair
    counts = [int(label.split(":")[1]) for label in pair]
    (out / token).mkdir()
    for kind, size, label in zip(("all", "unique"), counts, pair):
        path = out / token / (token + "_" + kind + ".bedpe.gz")
        with gzip.open(path, "wt") as stream:
            for i in range(size):
                stream.write(f"chrA\t1\t2\tchrA\t3\t4\t{label}-{i}\t{args['-mapq']}\t+\t-\n")
    a, b = counts
    rows.append([token, a, a, 1, a, 0, 1, 1, 0, 0, b, 1, 1, 1, 0, 0])
index = {path.name: path.read_text() for path in Path(args["-ref"]).parent.glob("*.bt2")}
with Path("receipt.json").open("x") as stream:
    json.dump(dict(arguments=sys.argv[1:], pairs=pairs, index=index), stream)
if args["-mapq"] == "0":
    sys.exit(0)  # Deliberate partial success for the second invocation.
with (out / "tracPre_summary.txt").open("x") as stream:
    header = [""] + [col.replace("{mapq}", args["-mapq"]) for col in COLUMNS]
    for row in [header, *rows]:
        stream.write("\t".join(map(str, row)) + "\n")
(out / "private.log").write_text("private")
'''


def command(*args, stdin=None):
    return json.loads(subprocess.check_output(args, input=stdin, timeout=20))


def prepare(cli, root):
    source = root / "source"
    shutil.copytree(SOURCE, source, ignore=shutil.ignore_patterns("fixtures", "__pycache__"))
    ref = json.loads((HERE / "conformance.json").read_bytes())[0]["reference"]
    refs, reads = root / "refs", root / "intake"
    shutil.copytree(HERE / "reference", refs / "reference")
    reads.mkdir()
    reference = root / "ref.json"
    reference.write_text(json.dumps(ref))
    labels = {}
    for sample, counts in zip(SAMPLES, [(5, 3), (7, 4)]):
        for mate, size in enumerate(counts, 1):
            name = f"{sample}_R{mate}.fq.gz"
            labels[name] = secrets.token_hex(6) + ":" + str(size)
            (reads / name).write_text(labels[name])

    base = command(cli, "pack", "compile", SOURCE, "--json")
    columns = [col["name"] for col in base["result_contract"]["formats"]["native-summary"]["columns"]][1:]
    columns[3] += " (mapq>={mapq})"
    entry = root / "tracPre2.py"
    entry.write_text("COLUMNS = " + repr(columns) + "\n" + RECORDER)
    target = root / "site"
    approved = root / "approved cli" / "helixweave"
    approved.parent.mkdir()
    shutil.copyfile(cli, approved)
    approved.chmod(0o700)
    manual = hashlib.sha256(Path(cli).read_bytes()).hexdigest()
    common = [sys.executable, "-B", source / "site/prepare.py", source / "../site", "--entry", entry,
              "--python", sys.executable, "--reads", reads, "--reference-root", refs,
              "--allow-subreaper", "--runtime-sha256", "1" * 64]
    args = [*common, "--reference", reference]

    def lock():
        return hashlib.sha256((source / "pack.lock.json").read_bytes()).hexdigest()

    def run_prepare(*validator):
        return subprocess.run([*args, *validator, "--lock-sha256", lock()],
                              capture_output=True, timeout=15)

    for option in (("--validator-sha256", manual), ("--helixweave", approved)):
        denied = run_prepare(*option)
        require(denied.returncode and b"locked tracPre2.py" in denied.stderr and not target.exists(),
                "real Pack accepted a substitute")
    # Only the disposable source copy trusts this unique recording entry.
    workflow = source / "workflow.yaml"
    workflow.write_text(workflow.read_text().replace(PIN, hashlib.sha256(entry.read_bytes()).hexdigest()))
    probe = command(cli, "pack", "compile", source, "--write", "--json")
    require(probe["result_contract"] == base["result_contract"], "result contract drift")
    conflict = run_prepare("--validator-sha256", manual, "--helixweave", approved)
    require(conflict.returncode and b"not allowed with argument" in conflict.stderr and
            not target.exists(), "accepted two helixweave sources")
    empty = run_prepare()
    require(empty.returncode and b"--validator-sha256" in empty.stderr and
            b"--helixweave" in empty.stderr and not target.exists(),
            "accepted missing helixweave source")
    locked = source / "pack.lock.json"
    locked.chmod(0o644)
    empty = root / "empty helixweave"
    empty.write_bytes(b"")
    empty.chmod(0o700)
    for invalid, reason in ((root / "missing-helixweave", b"regular"),
                            (root, b"regular"),
                            (locked, b"not executable"),
                            (empty, b"empty")):
        rejected = run_prepare("--helixweave", invalid)
        require(rejected.returncode and b"--helixweave" in rejected.stderr and
                str(invalid).encode() in rejected.stderr and reason in rejected.stderr and
                not target.exists(), "accepted invalid helixweave file")
    marker = root / "trap-executed"
    trap = root / "trap bin" / "helixweave"
    trap.parent.mkdir()
    trap.write_text("#!/bin/sh\n: > " + json.dumps(str(marker)) + "\n")
    trap.chmod(0o700)
    trap_digest = hashlib.sha256(trap.read_bytes()).hexdigest()
    command(*args, "--helixweave", trap, "--lock-sha256", lock())
    require(not marker.exists() and
            json.loads((target / "profile.json").read_bytes())["TableValidator"]["SHA256"] == trap_digest,
            "--helixweave was executed or its digest differed")
    shutil.rmtree(target)
    command(*args, "--validator-sha256", manual, "--lock-sha256", lock())
    manual_profile = (target / "profile.json").read_bytes()
    shutil.rmtree(target)
    # A site without a reference JSON must produce exactly the same seven members.
    direct = [*common, "--helixweave", approved, "--lock-sha256", lock(),
              "--assembly", ref["assembly"], "--reference-version", ref["version"],
              "--bowtie2-index", "reference/mock"]
    (refs / "linked").symlink_to(refs / "reference", target_is_directory=True)
    for fasta in ("../ref.json", "linked/mock.fa", "reference/missing.fa"):
        rejected = subprocess.run([*direct, "--fasta", fasta], capture_output=True, timeout=15)
        require(rejected.returncode and not target.exists(), "accepted invalid FASTA")
    mixed = run_prepare("--helixweave", approved, "--bowtie2-index", "reference/mock")
    require(mixed.returncode and not target.exists(), "accepted conflicting reference options")
    member = refs / "reference/mock.rev.2.bt2"
    member.rename(refs / "held")
    missing = subprocess.run([*direct, "--fasta", "reference/mock.fa"], capture_output=True, timeout=15)
    require(missing.returncode and not target.exists(), "accepted incomplete short index")
    (refs / "held").rename(member)
    command(*direct, "--fasta", "reference/mock.fa")
    generated = json.loads((target / "site.json").read_bytes())["Reference"]
    require(generated == dict(ref, name="hitrac"), "reference closure drift")
    shutil.rmtree(target)
    command(*args, "--helixweave", approved, "--lock-sha256", lock())
    require((target / "profile.json").read_bytes() == manual_profile and
            json.loads(manual_profile)["TableValidator"] == {
                "ID": "helixweave-tables", "Version": "1", "SHA256": manual},
            "--helixweave changed the validator record")
    require(not (target / "pack/fixtures").exists(), "site contains example outputs")
    cfg = target / "site.json"
    checked = command(cli, "pack", "import", target / "pack", "--config", cfg,
                      "--lock-sha256", lock(), "--check-reference", ref["version"], "--json")
    require(checked["checked_reference"] == ref["version"], checked)
    return target, labels


def session(site, password, server):
    origin = json.loads((site / "site.json").read_bytes())["Origin"]
    cookies = http.cookiejar.CookieJar()
    client = urllib.request.build_opener(urllib.request.ProxyHandler({}),
                                        urllib.request.HTTPCookieProcessor(cookies))

    def api(method, path, data=None, raw=False):
        headers = {"Content-Type": "application/json", "Origin": origin}
        for cookie in cookies:
            if cookie.name == "helixweave_csrf":
                headers["X-CSRF-Token"] = cookie.value
        body = None if data is None else json.dumps(data).encode()
        request = urllib.request.Request(origin + "/api/v1/" + path, body, headers, method=method)
        try:
            with client.open(request, timeout=10) as response:
                return response.read() if raw else json.load(response)
        except urllib.error.HTTPError as err:
            raise RuntimeError(path, err.code, err.read()) from err

    deadline = time.monotonic() + 10
    while server.poll() is None and time.monotonic() < deadline:
        try:
            api("POST", "auth/login", {"username": "test", "password": password})
            return api
        except urllib.error.URLError:
            time.sleep(0.05)
    raise RuntimeError("temporary site unavailable")


def exercise(site, labels, api, partial=False, shared=None):
    workflows = api("GET", "workflows")["workflows"]
    require(len(workflows) == (2 if shared else 1), "unexpected catalog")
    workflow, = [w for w in workflows if w["name"].startswith("Hi-TrAC")]
    require("Pairing corrected · Not for quantitative use" in workflow["name"], "missing catalog warning")
    draft = WORKFLOW + "intake-draft"
    current = api("GET", draft)
    config = {"mapq": 0, "p": 8} if partial else CONFIG
    edit = dict(draft_id=current["draft_id"], contract_sha256=current["contract_sha256"],
                base_revision=current["revision"], config=config, options={})
    update = dict(edit, sample_rows=current["sample_rows"])
    if not partial:
        scan = {"root_id": "intake"}
        if shared:
            scan.update({key: edit[key] for key in ("draft_id", "contract_sha256", "base_revision")})
        proposal = api("POST", "intake-scans", scan)["pairing_proposal"]
        update["commands"] = [dict(type="apply_pairing", pairing_proposal_id=proposal["proposal_id"],
                                   proposal_digest=proposal["proposal_digest"])]
    saved = api("PUT", draft, update)
    samples = [row["cells"] for row in saved["sample_rows"]]
    require([r["sample_id"] for r in samples] == SAMPLES, samples)
    snap = api("POST", WORKFLOW + "validate", dict(edit, base_revision=saved["revision"],
               mode="issue_snapshot", samples=samples))
    require(snap["valid"], snap)
    run = api("POST", WORKFLOW + "runs", dict(create_key="partial" if partial else "create",
              snapshot_id=snap["snapshot_id"],
              snapshot_sha256=snap["snapshot_sha256"]))["run"]["run_id"]
    path = "runs/" + run
    api("POST", path + "/preflight", {"expected_run_revision": 1})
    preview = [sys.executable, "-B", site / "preview.py", run]
    if not partial:
        # An operator must not see a plausible preview for a changed interpreter binding.
        runtime = site / "runtime.json"
        original = runtime.read_bytes()
        runtime.write_text(json.dumps(dict(json.loads(original), python_sha256="0" * 64)))
        denied = subprocess.run(preview, capture_output=True, timeout=10)
        require(denied.returncode and not denied.stdout and b"site binding changed" in denied.stderr,
                "accepted runtime drift")
        runtime.write_bytes(original)
    review = command(*preview)
    require("Pairing corrected" in review["usage_warning"] and
            "Not for quantitative use" in review["usage_warning"], "missing preflight warning")
    require(review["pack_lock_sha256"] == hashlib.sha256((site / "pack/pack.lock.json").read_bytes()).hexdigest()
            and review["entry_sha256"] == hashlib.sha256((site / "pack" / review["entry"]).read_bytes()).hexdigest(),
            "preview does not identify the prepared Pack and entry")
    require(review["snapshot_sha256"] == snap["snapshot_sha256"] and
            review["parameters"] == dict(config, n=1, fasta="reference/mock.fa",
                                         bowtie2_index="reference/mock"), review)
    require(review["arguments"] == ["-fqd", "reads", "-o", "output", "-ref", "index/genome",
                                    "-n", "1", "-p", str(config["p"]), "-mapq", str(config["mapq"])], review)
    require(review["owners"] == dict(zip(["s000001", "s000002"], SAMPLES)), review)
    work = (shared or site) / "work_root" / "runs" / run
    require(not list(work.rglob("receipt.json")) and api("GET", path)["run"]["state"] == "planned",
            "preview executed the entry")
    api("POST", path + "/start", dict(schema_version="run-start-v1", mode="initial",
        expected_run_revision=3, operation_key="start", parent_attempt_id=None, cache_envelope_sha256=None))
    deadline = time.monotonic() + 30
    while True:
        status = api("GET", path)["run"]
        if status["state"] in ("succeeded", "failed", "verification_failed") or time.monotonic() > deadline:
            break
        time.sleep(0.1)
    require(not status["resume_eligible"], status)
    receipt, = work.rglob("receipt.json")
    call = json.loads(receipt.read_bytes())
    require(call["arguments"] == review["arguments"], call)
    if partial:
        require(status["state"] == "failed" and status["current_generation_id"] is None, status)
        print(json.dumps(dict(synthetic=True, missing_summary="rejected", arguments=call["arguments"],
                              generation=None)))
        return
    require(status["state"] == "succeeded", status)
    require(call["index"] == {p.name.replace("mock", "genome"): p.read_text()
                             for p in (HERE / "reference").glob("*.bt2")}, call)
    query = "?generation_id=" + status["current_generation_id"]
    artifacts = api("GET", path + "/artifacts" + query)["artifacts"]
    inventory = {item["artifact_id"]: item["scope"] for item in artifacts}
    expected = {"hitrac_summary": {"kind": "run"}}
    for token, sample in review["owners"].items():
        files = [f"{sample}_R{i}.fq.gz" for i in (1, 2)]
        require(review["pairs"][token] == files and call["pairs"][token] == [labels[f] for f in files], call)
        for role, kind, name in zip(("all", "no_bg"), ("all", "unique"), files):
            expected[f"hitrac_bedpe_{role}.{token}"] = {"kind": "sample", "id": sample}
            url = f"{path}/artifacts/hitrac_bedpe_{role}.{token}/download"
            downloaded = api("GET", url + query, raw=True)
            original = receipt.parent / "output" / token / f"{token}_{kind}.bedpe.gz"
            require(downloaded == original.read_bytes(), "BEDPE changed")
            rows = gzip.decompress(downloaded).decode().splitlines()
            require([r.split("\t")[6] for r in rows] ==
                    [f"{labels[name]}-{i}" for i in range(int(labels[name].split(":")[1]))], token)
    require(inventory == expected and len(artifacts) == 5, inventory)
    summary = api("GET", path + "/artifacts/hitrac_summary/download" + query, raw=True)
    require(summary == (receipt.parent / "output/tracPre_summary.txt").read_bytes(), "summary changed")
    metrics = api("GET", path + "/qc-metrics" + query)["metrics"]
    require(len(metrics) == 4 and all(m["source_artifact_id"] == "hitrac_summary" for m in metrics), metrics)
    counts = {(m["sample_id"], m["metric_key"]): m["value"] for m in metrics}
    require(counts == {("A B", "all_pets"): "5", ("A B", "no_bg_pets"): "3",
                       ("A B ", "all_pets"): "7", ("A B ", "no_bg_pets"): "4"}, metrics)
    print(json.dumps(dict(synthetic=True, state=status["state"], owners=review["owners"],
                          arguments=call["arguments"], downloads=inventory,
                          metrics=[[*key, value] for key, value in counts.items()])))


def shared_site(cli, root, labels):
    # A second, synthetic default with its own reference grant and private volumes.
    source, primary, extra = root / "source", root / "primary", root / "extra"
    first = root / "first"
    shutil.copytree(source, first)
    wf = first / "workflow.yaml"
    wf.write_text(wf.read_text().replace("id: hitrac-preprocess", "id: first")
                  .replace("name: Hi-TrAC", "name: First"))
    command(cli, "pack", "compile", first, "--write", "--json")
    common = ["--entry", root / "tracPre2.py", "--python", sys.executable, "--helixweave", cli,
              "--runtime-sha256", "1" * 64, "--reads", root / "intake", "--reference-root", root / "refs",
              "--fasta", "reference/mock.fa", "--bowtie2-index", "reference/mock",
              "--assembly", "synthetic", "--allow-subreaper"]

    def digest(pack):
        return hashlib.sha256((pack / "pack.lock.json").read_bytes()).hexdigest()

    command(sys.executable, "-B", first / "site/prepare.py", primary, *common,
            "--lock-sha256", digest(first), "--reference-version", "first-ref")
    original = primary / "site.json"
    before = original.read_bytes()
    host = json.loads(before)
    roots = root / "roots.json"
    args = [sys.executable, "-B", source / "site/prepare.py", extra, *common,
            "--lock-sha256", digest(source), "--reference-version", "second-ref", "--site-roots", roots]
    for invalid in (host, dict(Volumes=host["Volumes"], ScanRoots={"intake": str(root)})):
        roots.write_text(json.dumps(invalid))
        denied = subprocess.run(args, capture_output=True, timeout=10)
        require(denied.returncode and not extra.exists(), "accepted excess fields or mismatched intake")
    roots.write_text(json.dumps({key: host[key] for key in ("Volumes", "ScanRoots")}))
    command(*args)
    entry = extra / "execution.json"
    settings = json.loads(entry.read_bytes())
    require(settings["ReferenceRevisions"] == ["second-ref"] and not (extra / "work_root").exists(),
            "wrong reference grant or private work volume")
    host["References"] = [host.pop("Reference"), json.loads((extra / "reference.json").read_bytes())]
    registry, candidate = root / "registry.json", root / "next.json"
    registry.write_text(json.dumps(host))
    checked = command(cli, "pack", "import", extra / "pack", "--config", registry, "--lock-sha256",
                      digest(source), "--check-reference", "second-ref", "--json")
    require(checked["checked_reference"] == "second-ref", checked)
    version = json.loads((source / "pack.lock.json").read_bytes())["version"]
    report = command(cli, "pack", "add-execution", entry, "--config", registry, "--version", version,
                     "--lock-sha256", digest(source), "--out", candidate, "--json")
    require(report["action"] == "add_execution" and report["written"] and
            json.loads(candidate.read_bytes()) == dict(host, ExecutionPacks=[settings]) and
            host["ReferenceRevisions"] == ["first-ref"] and original.read_bytes() == before, report)
    password = secrets.token_hex(16)
    command(cli, "auth", "bootstrap", "--username", "test", "--config", original, "--json",
            stdin=password.encode())
    with subprocess.Popen([cli, "serve", "--config", candidate], stdout=subprocess.DEVNULL) as server:
        try:
            exercise(extra, labels, session(primary, password, server), shared=primary)
        finally:
            server.terminate()
            server.wait(timeout=15)
    print("add_execution: shared preview, launch, QC and downloads passed")


def main(cli):
    with tempfile.TemporaryDirectory() as temp:
        site, labels = prepare(cli, Path(temp))
        cfg, password = site / "site.json", secrets.token_hex(16)
        command(cli, "auth", "bootstrap", "--username", "test", "--config", cfg, "--json",
                stdin=password.encode())
        with subprocess.Popen([cli, "serve", "--config", cfg], stdout=subprocess.DEVNULL) as server:
            try:
                api = session(site, password, server)
                exercise(site, labels, api)
                exercise(site, labels, api, partial=True)
            finally:
                server.terminate()
                server.wait(timeout=15)
        shared_site(cli, Path(temp), labels)


if __name__ == "__main__":
    main(sys.argv[1])
