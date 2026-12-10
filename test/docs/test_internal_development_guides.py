"""Contents of the internal CI and source-checkout handbooks."""

from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[2]
DOCS_PATH = REPO_ROOT / "docs/development/real-execution-harness.md"


REQUIRED_MENTIONS = (
    "platform-real-execution",
    "platform_real_execution",
    "test/workers/test_redis_process_integration.py",
    "test/workers/test_tiny_execution_e2e.py",
    "test/workers/test_cancellation_e2e.py",
    "test/real_execution/test_scientific_tiny_preprocessing.py",
    "test/real_execution/test_pseudoreplicate_splitting.py",
    "test/real_execution/test_cuttag_fragment_size.py",
    "test/real_execution",
    "HELIXWEAVE_REQUIRE_REAL_EXECUTION",
    "workflow_dispatch",
    "nightly",
    "published",
    "container-smoke",
    "scripts/smoke_container_runner.sh",
    "profiles/default",
    "profiles/hpc",
    "docs/container-usage.md",
)


def test_real_execution_harness_doc_exists():
    assert DOCS_PATH.is_file(), f"Missing harness policy doc: {DOCS_PATH}"


def test_real_execution_harness_doc_mentions_required_entry_points():
    text = DOCS_PATH.read_text(encoding="utf-8")
    missing = [m for m in REQUIRED_MENTIONS if m not in text]
    assert not missing, f"Doc missing required references: {missing}"


def test_documented_redis_secret_provisioning():
    document = DOCS_PATH.read_text(encoding="utf-8")
    assert "environment secret\n`ENCODE_PIPELINE_TEST_REDIS_URL`" in document
    assert "Create\nthe secret before any protected run" in document
    assert "authorized operator" in document


def test_documented_python_timing_budgets_match_the_workflow():
    harness = (REPO_ROOT / "docs" / "development" / "harness.md").read_text(
        encoding="utf-8"
    )
    assert "| Deterministic Python shards | 20 min | 45 min |" in harness
    assert "| `fast-checks` aggregate | 1 min | 10 min |" in harness
