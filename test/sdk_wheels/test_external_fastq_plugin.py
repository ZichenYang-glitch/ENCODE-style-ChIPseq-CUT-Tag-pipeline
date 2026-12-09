"""Run the wheel rehearsal offline with the deterministic suite's locked dependencies."""

from rehearse import rehearse


def test_external_fastq_plugin(tmp_path):
    rehearse(tmp_path, locked_test_dependencies=True)
