"""Run the deterministic quickstart validate-to-results loop."""

from __future__ import annotations

import json
import os
from pathlib import Path
import subprocess


def main(root: Path | None = None) -> int:
    runtime_root = root or Path(os.environ.get("HELIXWEAVE_QUICKSTART_ROOT", "/data"))
    inputs = json.loads((runtime_root / "demo-inputs.json").read_text(encoding="utf-8"))
    os.chdir(runtime_root / "demo-project")
    validated = subprocess.run(
        [
            "helixweave",
            "validate",
            "--workflow",
            inputs["workflowId"],
            "--config",
            inputs["configPath"],
            "--samples",
            inputs["samplesPath"],
            "--reference-profile-revision-id",
            inputs["referenceProfileRevisionId"],
            "--json",
        ],
        check=False,
        capture_output=True,
        text=True,
    )
    print(validated.stdout, end="")
    print(validated.stderr, end="")
    if validated.returncode != 0:
        return validated.returncode
    snapshot_id = json.loads(validated.stdout)["snapshot_id"]
    if not isinstance(snapshot_id, str) or not snapshot_id.startswith("vsnap_"):
        return 1
    executed = subprocess.run(
        ["helixweave", "run", "--snapshot", snapshot_id, "--wait", "--json"],
        check=False,
        capture_output=True,
        text=True,
    )
    print(executed.stdout, end="")
    print(executed.stderr, end="")
    return executed.returncode


if __name__ == "__main__":
    raise SystemExit(main())
