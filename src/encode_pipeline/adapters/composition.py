"""Bundled deployment factories."""

from encode_pipeline.platform.discovery import BundledFactory
from encode_pipeline.adapters.encode import EncodeStyleWorkflowAdapter
from encode_pipeline.adapters.bulk_rnaseq.deployment import (
    load_default_bulk_rnaseq_adapter,
)
from encode_pipeline.adapters.hitrac_preprocess.deployment import (
    load_default_hitrac_adapter,
)


encode_factory = BundledFactory(
    lambda environ: EncodeStyleWorkflowAdapter(), trusted_commands=True
)
bulk_factory = BundledFactory(load_default_bulk_rnaseq_adapter)
hitrac_factory = BundledFactory(load_default_hitrac_adapter)
