"""Exercise the standalone command and real offline verifier on synthetic G1 files."""

import hashlib
import json
import os
import shutil
import sqlite3
import subprocess
import sys
import tempfile
import unittest
from concurrent.futures import ThreadPoolExecutor
from contextlib import closing
from pathlib import Path

CLI = Path(__file__).resolve().with_name("helixfolio")
G1 = CLI.parents[2] / "cmd" / "helixweave" / "testdata" / "g1"


def read(path):
    return json.loads(path.read_bytes())


def write(path, value):
    data = json.dumps(value, ensure_ascii=False, separators=(",", ":")).encode()
    path.write_bytes(data)
    return {"size_bytes": len(data), "sha256": hashlib.sha256(data).hexdigest()}


def snapshot(directory):
    return {
        p.relative_to(directory): p.read_bytes()
        for p in directory.rglob("*")
        if p.is_file()
    }


def fixture(source, version="1", samples=("001", "1", "001")):
    """Reseal synthetic sample rows without changing the fixture in the repository."""
    shutil.copytree(G1, source)
    manifest = read(source / "manifest.json")
    bundle = read(source / "bundle.json")
    lock = read(source / "lock.json")
    bundle["run_id"] = lock["run_id"] = "synthetic"
    bundle["generation_id"] = lock["generation"] = "g-" + version
    bundle["attempt_id"] = lock["attempt_id"] = version
    files = manifest["files"]
    files["samples.json"] = write(source / "samples.json", {"samples": samples})
    bundle["documents"]["samples.json"] = files["samples.json"]
    files["bundle.json"] = write(source / "bundle.json", bundle)
    files["lock.json"] = write(source / "lock.json", lock)
    seal = write(source / "manifest.json", manifest)
    details = [
        {
            "display_name": "同名",
            "source_id": "0007",
            "batch_id": "批次 1",
            "cell_type": "T cell",
            "experiment_type": "RNA-seq",
            "condition": "A",
        },
        {"display_name": "同名", "cell_type": "B cell", "condition": "B"},
        {},
    ]
    return {
        "run_id": "synthetic",
        "generation_id": "g-" + version,
        "attempt_id": version,
        "manifest_sha256": seal["sha256"],
        "bundle_json": (source / "bundle.json").read_text(),
        "bundle_json_sha256": files["bundle.json"]["sha256"],
        "sample_annotations": [
            {"sample_id": sample, "row_id": f"r{i}", "annotations": details[i]}
            for i, sample in enumerate(samples)
        ],
    }


class HelixFolioTest(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.base = Path(temp.name)
        self.root = self.base / "冷盘 #1?"
        self.catalog = self.root / "catalog.sqlite"
        self.source = self.base / "input"
        self.generation = self.root / "runs/synthetic/g-1"
        self.receipt = self.root / "receipts/synthetic/g-1.json"
        self.handoff = self.base / "handoff.json"
        self.destination = self.base / "new"
        self.data = fixture(self.source)
        write(self.handoff, self.data)

    def cli(self, *args, root=None, fail=False, offline=False):
        result = subprocess.run(
            [sys.executable, CLI, "--root", root or self.root, *args, "--json"],
            env={**os.environ, "PATH": str(self.base)} if offline else None,
            capture_output=True, text=True, timeout=10,
        )
        self.assertNotIn("Traceback", result.stderr)
        if fail:
            self.assertNotEqual(result.returncode, 0, result.stdout)
            self.assertTrue(result.stderr)
            return
        self.assertEqual(result.returncode, 0, result.stderr)
        return json.loads(result.stdout)

    def archive(self, **kwargs):
        return self.cli("archive", self.source, "--handoff", self.handoff, **kwargs)

    def test_legacy_without_handoff_and_offline_search(self):
        result = self.cli("archive", G1)
        self.assertEqual(result["status"], "archived")
        self.assertEqual(self.cli("archive", G1)["status"], "unchanged")
        rows = self.cli("search", "--workflow", "sample-count", offline=True)["matches"]
        self.assertEqual([r["sample_id"] for r in rows], ["A", "B"])
        self.assertTrue(all(r["display_name"] is r["row_id"] is None for r in rows))
        self.assertEqual(self.cli("reindex")["generations"], 1)
        self.cli("reindex", offline=True, fail=True)

    def test_generation_without_samples_remains_searchable(self):
        source = self.base / "empty"
        fixture(source, samples=())
        self.cli("archive", source)
        self.cli("reindex")
        result = self.cli("search", "--run-id", "synthetic")
        self.assertEqual(result["samples_in_generations"], 0)
        self.assertEqual(result["generations"], 1)
        self.assertEqual(len(result["matches"]), 1)
        self.assertIsNone(result["matches"][0]["sample_id"])
        self.assertIsNone(result["matches"][0]["sample_index"])
        self.assertEqual(self.cli("search", "--sample-id", "A")["matches"], [])

    def test_matching_keeps_input_order_duplicate_ids_and_text(self):
        before = snapshot(self.source)
        self.archive()
        self.assertEqual(snapshot(self.source), before)
        self.assertEqual(snapshot(self.generation), before)
        rows = self.cli("search", "--sample-id", "001")["matches"]
        self.assertEqual([(r["row_id"], r["sample_index"]) for r in rows], [("r0", 1), ("r2", 3)])
        names = self.cli("search", "--display-name", "同名")["matches"]
        self.assertEqual([r["sample_id"] for r in names], ["001", "1"])
        result = self.cli(
            "search", "--batch-id", "批次 1", "--cell-type", "T cell",
            "--experiment-type", "RNA-seq", "--condition", "A", "--source-id", "0007",
            "--run-id", "synthetic", "--generation-id", "g-1", "--workflow-version", "1.0.0",
        )
        self.assertEqual(result["matches"], [rows[0]])
        self.assertEqual(self.cli("search", "--cell-type", "T cell", "--condition", "B")["matches"], [])
        self.assertEqual(self.cli("search", "--sample-id", "' OR 1=1")["matches"], [])
        self.cli("export", self.destination, "--sample-id", "missing", fail=True)
        self.assertFalse(self.destination.exists())

    def test_export_deduplicates_whole_generations_and_supports_relocation(self):
        self.archive()
        second = self.base / "v2"
        write(self.handoff, fixture(second, "2"))
        self.cli("archive", second, "--handoff", self.handoff)
        self.cli("archive", G1)
        result = self.cli("export", self.destination, "--sample-id", "001")
        self.assertEqual(result["matched_rows"], 4)
        self.assertEqual(result["generations"], 2)
        self.assertEqual(result["samples_in_generations"], 6)
        self.assertEqual(snapshot(self.destination / "runs/synthetic/g-1"), snapshot(self.source))
        self.assertEqual(snapshot(self.destination / "runs/synthetic/g-2"), snapshot(second))
        self.cli("export", self.destination, fail=True)
        moved = self.base / "moved"
        self.destination.rename(moved)
        (moved / "catalog.sqlite").unlink()
        self.assertEqual(self.cli("reindex", root=moved)["generations"], 2)
        self.assertEqual(len(self.cli("search", "--sample-id", "1", root=moved)["matches"]), 2)
        self.assertEqual(self.cli("search", "--sample-id", "A", root=moved)["matches"], [])

    def test_retry_conflict_and_corruption_leave_prior_records_intact(self):
        with ThreadPoolExecutor(max_workers=2) as pool:
            results = list(pool.map(lambda _: self.archive(), range(2)))
        self.assertEqual(sorted(r["status"] for r in results), ["archived", "unchanged"])
        before = snapshot(self.root)
        changed = self.base / "changed"
        fixture(changed, samples=("X", "Y", "Z"))
        self.cli("archive", changed, fail=True)
        self.data["sample_annotations"][1]["annotations"]["condition"] = "C"
        write(self.handoff, self.data)
        self.archive(fail=True)
        (self.source / "data/counts.tsv").write_text("invalid")
        self.cli("archive", self.source, fail=True)
        self.assertEqual(snapshot(self.root), before)

    def test_interrupted_publication_can_resume_with_same_receipt(self):
        self.archive()
        self.generation.rename(self.base / "interrupted")
        self.cli("reindex", fail=True)
        self.assertEqual(self.archive()["status"], "archived")
        self.assertEqual(snapshot(self.generation), snapshot(self.source))

    def test_invalid_handoffs_are_rejected_before_publication(self):
        rows = self.data["sample_annotations"]
        for key, value in (
            ("run_id", "another"), ("attempt_id", "2"), ("generation_id", "g-2"),
            ("manifest_sha256", "0" * 64), ("bundle_json", "{}"),
            ("bundle_json_sha256", "1" * 64), ("pruned_artifact_ids", ["counts"]),
            ("sample_annotations", None), ("sample_annotations", rows[:2]),
            ("sample_annotations", [rows[1], rows[0], rows[2]]),
            ("sample_annotations", [rows[0], rows[1], rows[0]]),
        ):
            with self.subTest(key=key, value=value):
                write(self.handoff, {**self.data, key: value})
                self.archive(fail=True)
        for bad in (
            {"extra": "X"}, {"source_id": 1}, {"display_name": "X" * 257},
            {"batch_id": "x/y"}, {"cell_type": "X\u0085Y"}, {"condition": "A\\B"},
        ):
            rows[0]["annotations"] = bad
            write(self.handoff, self.data)
            self.archive(fail=True)
        self.handoff.write_text('{"run_id":"A","run_id":"B"}')
        self.archive(fail=True)
        self.assertEqual(snapshot(self.root), {})

    def test_reindex_and_batch_export_fail_closed_on_damaged_archive(self):
        self.archive()
        second = self.base / "v2"
        write(self.handoff, fixture(second, "2"))
        self.cli("archive", second, "--handoff", self.handoff)
        before = self.catalog.read_bytes()
        damaged = self.generation.parent / "g-2/data/counts.tsv"
        damaged.unlink()
        self.cli("reindex", fail=True)
        self.cli("export", self.destination, fail=True)
        self.assertEqual(self.catalog.read_bytes(), before)
        self.assertFalse(self.destination.exists())
        self.assertEqual(self.cli("search", offline=True)["generations"], 2)
        self.cli("archive", second, "--handoff", self.handoff, fail=True)
        self.assertFalse(damaged.exists())

    def test_corrupt_receipts_and_spoofed_sqlite_hits_do_not_drive_export(self):
        self.archive()
        for column, invalid in (
            ("run_id", "../elsewhere"), ("generation_id", "."), ("sample_index", -3),
            ("cell_type", "changed"), ("manifest_sha256", "0" * 64),
        ):
            with closing(sqlite3.connect(self.catalog)) as db, db:
                db.execute(f"UPDATE samples SET {column}=? WHERE sample_index=1", (invalid,))
            self.cli("export", self.destination, fail=True)
            self.assertFalse(self.destination.exists())
            self.cli("reindex")
        before = self.catalog.read_bytes()
        receipt = read(self.receipt)
        receipt["record"]["sample_annotations"][0]["annotations"]["condition"] = "changed"
        write(self.receipt, receipt)
        self.cli("reindex", fail=True)
        self.cli("search", fail=True)
        self.cli("export", self.destination, fail=True)
        self.assertEqual(self.catalog.read_bytes(), before)
        self.assertFalse(self.destination.exists())

    def test_unrelated_catalog_and_symlinks_are_never_overwritten(self):
        self.archive()
        self.catalog.unlink()
        with closing(sqlite3.connect(self.catalog)) as db:
            db.execute("CREATE TABLE unrelated (n INTEGER)")
        before = self.catalog.read_bytes()
        self.archive(fail=True)
        self.cli("reindex", fail=True)
        self.assertEqual(before, self.catalog.read_bytes())
        other = self.base / "other.sqlite"
        self.catalog.rename(other)
        self.catalog.symlink_to(other)
        self.cli("reindex", fail=True)
        self.cli("search", fail=True)
        self.assertEqual(other.read_bytes(), before)
        self.catalog.unlink()
        self.cli("reindex")
        self.receipt.rename(self.base / "outside.json")
        self.receipt.symlink_to(self.base / "outside.json")
        self.cli("export", self.destination, fail=True)
        self.cli("reindex", fail=True)

    def test_no_nesting_or_writing_in_another_generation(self):
        before = snapshot(self.source)
        self.archive(root=self.source / "accidental", fail=True)
        self.archive(root=self.base, fail=True)
        self.assertFalse((self.source / "accidental").exists())
        self.archive()
        self.cli("export", self.root / "copies", fail=True)
        self.cli("export", self.source / "data/accidental", fail=True)
        other = self.base / "other"
        self.cli("archive", G1, root=other)
        self.cli("export", self.generation / "copies", root=other, fail=True)
        self.cli("archive", G1, root=self.generation / "data/accidental", fail=True)
        self.assertEqual(snapshot(self.source), before)
        self.assertEqual(snapshot(self.generation), before)

    def test_incomplete_generation_links_and_special_files(self):
        alias = self.base / "alias"
        alias.symlink_to(self.source)
        self.cli("archive", alias, fail=True)
        self.archive(root=alias / "nested", fail=True)
        self.assertFalse((self.source / "nested").exists())
        data = self.source / "data/counts.tsv"
        other = self.base / "saved"
        data.rename(other)
        self.archive(fail=True)
        data.symlink_to(other)
        self.archive(fail=True)
        data.unlink()
        data.hardlink_to(other)
        self.archive(fail=True)
        data.unlink()
        os.mkfifo(data)
        self.archive(fail=True)
        data.unlink()
        data.write_bytes(b"corrupt")
        self.archive(fail=True)
        self.assertEqual(snapshot(self.root), {})


if __name__ == "__main__":
    unittest.main()
