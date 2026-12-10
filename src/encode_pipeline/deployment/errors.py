"""Compatibility imports for existing deployment callers."""

from encode_pipeline.release_errors import DeploymentError, DeploymentIssue, fail

__all__ = ["DeploymentError", "DeploymentIssue", "fail"]
