"""Bundled deployment factories."""

from encode_pipeline.platform.discovery import BundledFactory
from encode_pipeline.adapters.encode import EncodeStyleWorkflowAdapter
from encode_pipeline.adapters.hitrac_preprocess.deployment import (
    load_default_hitrac_adapter,
)


encode_factory = BundledFactory(
    lambda environ: EncodeStyleWorkflowAdapter(), trusted_commands=True
)
hitrac_factory = BundledFactory(load_default_hitrac_adapter)
