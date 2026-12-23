"""Bundled deployment factories."""

from encode_pipeline.platform.discovery import BundledFactory
from encode_pipeline.adapters.encode import EncodeStyleWorkflowAdapter


encode_factory = BundledFactory(
    lambda environ: EncodeStyleWorkflowAdapter(), trusted_commands=True
)
