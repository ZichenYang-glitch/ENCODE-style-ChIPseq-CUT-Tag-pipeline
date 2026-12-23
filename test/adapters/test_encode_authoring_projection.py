"""ENCODE authoring projection exposes only approved resource fields."""

from encode_pipeline.adapters.encode_authoring import build_encode_authoring_schema
from encode_pipeline.adapters.encode_authoring_projection import project_encode_fields
from encode_pipeline.adapters.hitrac_preprocess.authoring import (
    build_hitrac_authoring_schema,
)
from encode_pipeline.adapters.encode import _WORKFLOW_ID as ENCODE_WORKFLOW_ID


def test_encode_projection_keeps_resource_constraints_and_omits_schema_defaults():
    schema = build_encode_authoring_schema().to_dict()
    fields = project_encode_fields(ENCODE_WORKFLOW_ID, schema)

    assert fields is not None
    by_token = {field.token: field for field in fields}
    assert set(by_token) == {"config.threads", "options.cores"}
    assert by_token["config.threads"].constraint.minimum == 1
    assert by_token["config.threads"].constraint.maximum is None
    assert by_token["options.cores"].constraint.maximum == 1024
    rendered = str([field.public_dict() for field in fields])
    assert "default" not in rendered
    assert "description" not in rendered
    assert "8" not in rendered


def test_workflow_without_a_policy_has_no_projection():
    schema = build_hitrac_authoring_schema().to_dict()

    assert project_encode_fields("hitrac-preprocess", schema) is None


def test_encode_adapter_projection_matches_the_historical_field_catalog():
    from encode_pipeline.adapters.encode import EncodeStyleWorkflowAdapter
    from encode_pipeline.adapters.encode_authoring_projection import (
        explainable_issues,
        project_encode_authoring,
    )

    adapter = EncodeStyleWorkflowAdapter(catalog=())
    payload = adapter.schema().to_dict()
    projected = adapter.project_authoring_fields(payload)
    direct = project_encode_authoring(ENCODE_WORKFLOW_ID, payload)

    assert projected is not None and direct is not None
    assert [field.public_dict() for field in projected.fields] == [
        field.public_dict()
        for field in project_encode_fields(ENCODE_WORKFLOW_ID, payload)
    ]
    assert [issue.public_dict() for issue in projected.issues] == [
        issue.public_dict() for issue in explainable_issues()
    ]
    assert projected == direct


def test_projection_identity_matches_stored_drafts():
    from encode_pipeline.adapters.encode_authoring_projection import explainable_issues
    from encode_pipeline.platform.authoring import projection_identity_digest

    schema = build_encode_authoring_schema().to_dict()
    fields = project_encode_fields(ENCODE_WORKFLOW_ID, schema)
    assert fields is not None
    assert (
        projection_identity_digest(ENCODE_WORKFLOW_ID, fields, explainable_issues())
        == "b3ea5bb01c2457fc788508187d967445c1eca0f1c95f26d0a6560b6a497ac71b"
    )
