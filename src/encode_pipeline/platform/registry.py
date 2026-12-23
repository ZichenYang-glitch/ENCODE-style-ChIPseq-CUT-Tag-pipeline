"""Compatibility imports for the legacy Python host."""

from helixweave._registry import (
    normalize_adapter as normalize_adapter,
    WorkflowRegistry as WorkflowRegistry,
    declares_workflow_execution as declares_workflow_execution,
)
