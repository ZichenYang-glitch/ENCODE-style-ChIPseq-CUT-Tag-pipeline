"""Run against the installed example wheel."""

from decimal import Decimal
import json
from pathlib import Path
import unittest
from tempfile import TemporaryDirectory

from helixweave import sdk
from helixweave.testing import AdapterConformanceCase, AdapterConformanceSuite
from fastq_qc_example.adapter import FastqQcAdapter, SOURCE_TYPE
from fastq_qc_example.runner import OUTPUT, statistics


class FastqQcTests(unittest.TestCase):
    def test_statistics(self):
        self.assertEqual(
            statistics(b"@one\nACGN\n+\nIIII\n@two\nGC\n+two\n!!\n"),
            {"reads": 2, "bases": 6, "gc_percent": 66.666667, "mean_q": 26.666667},
        )
        for content in (
            b"",
            b"@r\nA\n+\n",
            b"r\nA\n+\n!\n",
            b"@r\nAA\n+\n!\n",
            b"@r\nA\n+\n \n",
        ):
            with self.subTest(content=content), self.assertRaises(ValueError):
                statistics(content)

    def test_conformance(self):
        adapter = FastqQcAdapter()
        inputs = sdk.WorkflowInputs({"fastq": "@r\nAT\n+\nII\n"}, [{"sample_id": "A"}])
        invalid = sdk.WorkflowInputs({"fastq": "invalid"}, [{"sample_id": "."}])
        with TemporaryDirectory() as directory:
            root = Path(directory)
            data = json.dumps(statistics(inputs.config["fastq"].encode())).encode()
            path = root / OUTPUT
            path.parent.mkdir()
            path.write_bytes(data)
            source = sdk.QcSourceDocument(
                sdk.QcSourceArtifact("artifact-a", SOURCE_TYPE, OUTPUT), data
            )
            AdapterConformanceSuite.verify(
                AdapterConformanceCase(
                    adapter, inputs, invalid, root / "absent", root, (source,)
                )
            )
            qc = adapter.extract_qc(inputs, (source,)).value
            self.assertEqual(
                {metric.metric_key: metric.value for metric in qc}["mean_q"],
                Decimal(40),
            )
            self.assertTrue(adapter.extract_qc(inputs, ()).is_failure)
            self.assertTrue(adapter.plan_workspace(invalid, root).is_failure)
