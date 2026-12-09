"""An independently discoverable sample-plan adapter using only the public SDK."""

from datetime import datetime, timezone
from pathlib import Path

import helixweave.sdk as sdk


class SamplePlanPlugin:
    supports = (
        sdk.EXECUTION_CAPABILITY,
        sdk.WORKFLOW_SAMPLE_PLAN_CAPABILITY,
        sdk.MANAGED_INPUT_BINDING_CAPABILITY,
        sdk.MANAGED_INPUT_VALIDATION_CAPABILITY,
    )

    def describe(self):
        return sdk.AdapterDescriptor(
            metadata=sdk.WorkflowMetadata("sample-plan", "Sample plan", "1.0.0"),
            capabilities=sdk.WorkflowCapabilities(self.supports),
            sdk_api_version="1.0.0",
        )

    def schema(self):
        return sdk.WorkflowSchema(
            input_modes=sdk.WorkflowInputModes(samples=("inline_rows",))
        )

    def availability(self):
        return sdk.WorkflowAvailability()

    def capture_build_identity(self):
        return sdk.Result.success(
            sdk.WorkflowBuildIdentity(
                workflow_id="sample-plan",
                adapter_version="1.0.0",
                scheme="helixweave-identity-v1",
                logical_entrypoint="sample-plan",
                captured_at=datetime.now(timezone.utc),
                digest=None,
                sdk_api_version="1.0.0",
                authoring_schema_version="1.0.0",
                workspace_schema_version="1.0.0",
                persistence_capability="v1",
                plugin_name="sdk-sample-plan",
                upstream_release="1",
                engine_version="1",
                conda_lock_id="sample-plan-environment-v1",
            )
        )

    def plan_workspace(self, inputs, workspace):
        return sdk.Result.success(sdk.WorkspacePlan())

    def build_command(self, plan, workspace):
        return sdk.Result.success(sdk.CommandSpec(argv=("sample-plan",)))

    def normalize_sample_plans(self, plans):
        return [dict(plan) for plan in plans]

    def describe_workflow_sample_inputs(self, plans, *, sample_names):
        return tuple(
            sdk.InputFileRevisionSelection(
                sample_names[plan["sample_revision_id"]], 0, (plan["file_revision"],)
            )
            for plan in plans
        )

    def materialize_workflow_sample_rows(self, plans, *, sample_names, input_paths):
        return sdk.Result.success(
            [
                {
                    "library": sample_names[plan["sample_revision_id"]],
                    "source": input_paths[plan["file_revision"]],
                }
                for plan in plans
            ]
        )

    def locate_managed_input_path(self, inputs, *, key, occurrence):
        for row in inputs.samples:
            if row["library"] == key and occurrence == 0:
                return row["source"]
        raise ValueError("Unknown library input")

    def validate(self, inputs):
        if not inputs.samples or not all(
            Path(row["source"]).is_file() for row in inputs.samples
        ):
            return sdk.Result.failure([sdk.Issue("MISSING_SOURCE", "Missing source")])
        return sdk.Result.success(tuple(row["library"] for row in inputs.samples))

    def declare_input_uses(
        self, inputs, validated
    ) -> sdk.Result[sdk.AdapterInputUseContract]:
        return sdk.Result.success(
            sdk.AdapterInputUseContract(
                adapter_contract_version="library-v1",
                declarations=tuple(
                    sdk.InputUseDeclaration(
                        key=library,
                        occurrence=0,
                        capability_version="library-source-v1",
                        closure_contract_version="regular_file_v1",
                        allowed_provenance_modes=(
                            sdk.InputProvenanceMode.MANAGED_REVISION_V1,
                        ),
                    )
                    for library in validated
                ),
                allows_mixed=False,
            )
        )

    def validate_managed_input_uses(self, inputs, binding: sdk.InputUseBindingEnvelope):
        if [use.key for use in binding.input_uses] != [
            row["library"] for row in inputs.samples
        ]:
            return sdk.Result.failure([sdk.Issue("INVALID_LIBRARY", "Library differs")])
        return sdk.Result.success(True)
