"""Durable successful-validation snapshots and snapshot-only run creation."""

from __future__ import annotations

from collections.abc import Callable, Mapping
from contextlib import ExitStack
from datetime import datetime, timedelta, timezone
import os
from typing import cast
from uuid import uuid4
from pathlib import Path

from encode_pipeline.platform.adapters import (
    VALIDATION_CAPABILITY,
    InputUseDeclaringAdapter,
    declares_reference_binding,
    WorkflowAdapter,
    WorkflowInputs,
)
from encode_pipeline.platform.authentication import AuthenticatedPrincipal
from encode_pipeline.platform.authoring import PeriRunAuthorization
from encode_pipeline.platform.data_registry import (
    ProjectSampleBinding,
    ProjectSampleSelection,
)
from encode_pipeline.platform.input_registry import (
    AdapterInputUseContract,
    InputFile,
    InputFileRevision,
    InputFileRevisionSelection,
    InputUseBindingEnvelope,
    InputUseBindingPlan,
    build_input_use_binding_plan,
)
from encode_pipeline.services.input_file_access import (
    InputFileAccess,
    InputFileAccessError,
    watch_leaf_generation,
)
from encode_pipeline.services.private_storage_pools import (
    load_private_storage_pool_config,
)
from encode_pipeline.platform.registry import WorkflowRegistry
from encode_pipeline.platform.reference_profiles import ReferenceProfileRevisionSummary
from encode_pipeline.platform.experiment_catalog import CatalogError
from encode_pipeline.platform.results import Issue, Result
from encode_pipeline.platform.snapshots import (
    PAYLOAD_DIGEST_SCHEME,
    VALIDATION_EVIDENCE_OUTCOME,
    ValidatedInputSnapshot,
    ValidatedSnapshotRunCreation,
    build_workflow_inputs_digest,
    canonical_workflow_inputs_json,
)
from encode_pipeline.services.run_repositories import (
    InputBindingSelectionError,
    ProjectSampleSelectionError,
    ReferenceBindingSelectionError,
    RunRepository,
    ValidatedSnapshotBuildMismatchError as RepositoryBuildMismatchError,
    ValidatedSnapshotExpiredError as RepositoryExpiredError,
    ValidatedSnapshotReplayConflictError as RepositoryReplayConflictError,
)
from encode_pipeline.services.reference_profiles import ReferenceProfileService
from encode_pipeline.services.reference_profile_runtime import (
    ReferenceProfileBindingService,
)
from encode_pipeline.services.runs import RunService
from encode_pipeline.services.validation import ValidationService
from encode_pipeline.services.workflow_builds import WorkflowBuildIdentityProvider
from encode_pipeline.services.workflow_info import resolve_workflow_availability


DEFAULT_SNAPSHOT_TTL = timedelta(minutes=30)


class ValidatedSnapshotNotFoundError(RuntimeError):
    """Snapshot is absent or does not belong to the requested workflow."""


class ValidatedSnapshotExpiredError(RuntimeError):
    """Snapshot expired before its first atomic use."""


class ValidatedSnapshotStaleError(RuntimeError):
    """Snapshot refers to a workflow build that is no longer current."""


class ValidatedSnapshotReplayConflictError(RuntimeError):
    """Snapshot was already consumed with different run metadata."""


class ValidatedSnapshotDataInvalidError(RuntimeError):
    """Persisted snapshot or linked-run evidence failed validation."""


class ValidatedSnapshotBuildUnavailableError(RuntimeError):
    """The current workflow build identity could not be verified."""


class ValidatedSnapshotExecutionUnavailableError(RuntimeError):
    """Current deployment cannot admit execution for a new run."""


def _now_utc(clock: Callable[[], datetime]) -> datetime:
    value = clock()
    if (
        not isinstance(value, datetime)
        or value.tzinfo is None
        or value.utcoffset() is None
    ):
        raise ValueError("clock must return a timezone-aware datetime")
    return value.astimezone(timezone.utc)


def _build_unavailable_issue() -> Issue:
    return Issue(
        code="VALIDATION_WORKFLOW_BUILD_UNAVAILABLE",
        message="Workflow source identity could not be confirmed for validation.",
        source="workflow_build_identity",
        path="workflow",
    )


def _schema_unavailable_issue() -> Issue:
    return Issue(
        code="VALIDATION_WORKFLOW_SCHEMA_UNAVAILABLE",
        message="Workflow input contract could not be confirmed for validation.",
        source="workflow_schema",
        path="workflow",
    )


def _input_binding_refusal() -> Result[ValidatedInputSnapshot | None]:
    return Result.failure(
        [
            Issue(
                code="INPUT_BINDING_SELECTION_INVALID",
                message=(
                    "The selected input revisions are not eligible for "
                    "this validation snapshot."
                ),
                source="input_registry",
                path="input_selections",
            )
        ]
    )


def _input_use_contract_unavailable_issue() -> Issue:
    return Issue(
        code="INPUT_USE_CAPABILITY_UNAVAILABLE",
        message="The exact workflow input-use contract could not be confirmed.",
        source="input_registry",
        path="input_selections",
    )


class ValidatedInputService:
    """Validate adapter inputs and persist complete immutable success evidence."""

    def __init__(
        self,
        *,
        registry: WorkflowRegistry,
        validation_service: ValidationService,
        build_identity_provider: WorkflowBuildIdentityProvider,
        repository: RunRepository,
        reference_profile_binding_service: ReferenceProfileBindingService | None = None,
        reference_profile_catalog: ReferenceProfileService | None = None,
        input_registry: object | None = None,
        storage_pool_config_path: Path | None = None,
        snapshot_id_factory: Callable[[], str] | None = None,
        clock: Callable[[], datetime] | None = None,
        snapshot_ttl: timedelta = DEFAULT_SNAPSHOT_TTL,
    ) -> None:
        if not isinstance(registry, WorkflowRegistry):
            raise ValueError("registry must be a WorkflowRegistry")
        if not isinstance(validation_service, ValidationService):
            raise ValueError("validation_service must be a ValidationService")
        if not isinstance(snapshot_ttl, timedelta) or snapshot_ttl <= timedelta(0):
            raise ValueError("snapshot_ttl must be positive")
        provider_registry = getattr(build_identity_provider, "registry", registry)
        if provider_registry is not registry:
            raise ValueError("build_identity_provider registry must match registry")
        self._registry = registry
        self._validation_service = validation_service
        self._build_identity_provider = build_identity_provider
        self._repository = repository
        self._reference_profile_binding_service = reference_profile_binding_service
        self._reference_profile_catalog = reference_profile_catalog
        self._input_registry = input_registry
        self._storage_pool_config_path = storage_pool_config_path
        self._snapshot_id_factory = snapshot_id_factory or (
            lambda: f"vsnap_{uuid4().hex}"
        )
        self._clock = clock or (lambda: datetime.now(timezone.utc))
        self._snapshot_ttl = snapshot_ttl

    def validate(
        self,
        workflow_id: str,
        inputs: WorkflowInputs,
        *,
        project_sample_selection: ProjectSampleSelection | None = None,
        input_file_revision_selections: tuple[InputFileRevisionSelection, ...] = (),
        reference_profile_revision_id: str | None = None,
        experiment_revision_id: str | None = None,
    ) -> Result[ValidatedInputSnapshot | None]:
        """Return a durable snapshot only after stable successful validation."""
        input_file_revision_selections = tuple(input_file_revision_selections)
        if any(
            not isinstance(selection, InputFileRevisionSelection)
            for selection in input_file_revision_selections
        ):
            raise ValueError(
                "input_file_revision_selections must contain exact selections"
            )
        try:
            adapter = self._registry.get(workflow_id)
        except KeyError:
            result = self._validation_service.validate(workflow_id, inputs)
            return Result.failure(result.issues)
        if VALIDATION_CAPABILITY not in adapter.capabilities.supports:
            result = self._validation_service.validate(workflow_id, inputs)
            return Result.failure(result.issues)
        reference_evidence = None
        validation_adapter = adapter
        validation_inputs = inputs
        if declares_reference_binding(adapter):
            if reference_profile_revision_id is None:
                return Result.failure(
                    [
                        Issue(
                            code="REFERENCE_PROFILE_REQUIRED",
                            message="A Reference Profile revision is required.",
                            source="reference_profile",
                            path="reference_profile_revision_id",
                        )
                    ]
                )
            if self._reference_profile_binding_service is None:
                return Result.failure(
                    [
                        Issue(
                            code="REFERENCE_PROFILE_UNAVAILABLE",
                            message="The selected Reference Profile is unavailable.",
                            source="reference_profile",
                            path="reference_profile_revision_id",
                        )
                    ]
                )
            resolved_reference = (
                self._reference_profile_binding_service.resolve_selection(
                    workflow_id,
                    reference_profile_revision_id,
                    inputs,
                    require_enabled=True,
                )
            )
            if resolved_reference.is_failure or resolved_reference.value is None:
                return Result.failure(resolved_reference.issues)
            validation_adapter = cast(
                WorkflowAdapter,
                resolved_reference.value.bound_reference.adapter,
            )
            validation_inputs = resolved_reference.value.bound_reference.inputs
            reference_evidence = resolved_reference.value.evidence
        elif reference_profile_revision_id is not None:
            return Result.failure(
                [
                    Issue(
                        code="REFERENCE_PROFILE_INCOMPATIBLE",
                        message=(
                            "The selected Reference Profile is incompatible with "
                            "this workflow."
                        ),
                        source="reference_profile",
                        path="reference_profile_revision_id",
                    )
                ]
            )
        declares_input_uses = isinstance(adapter, InputUseDeclaringAdapter)
        if input_file_revision_selections and not declares_input_uses:
            return Result.failure(
                [
                    Issue(
                        code="INPUT_USE_CAPABILITY_UNAVAILABLE",
                        message=(
                            "The exact workflow input use does not support "
                            "managed revision selection."
                        ),
                        source="input_registry",
                        path="input_selections",
                    )
                ]
            )
        if input_file_revision_selections and project_sample_selection is None:
            return Result.failure(
                [
                    Issue(
                        code="INPUT_BINDING_SELECTION_INVALID",
                        message=(
                            "Managed input revisions require an exact Project "
                            "and SampleRevision selection."
                        ),
                        source="input_registry",
                        path="project_id",
                    )
                ]
            )

        availability = resolve_workflow_availability(adapter, registry=self._registry)
        if input_file_revision_selections and availability.execution != "available":
            return Result.failure(
                [
                    Issue(
                        code="INPUT_USE_CAPABILITY_UNAVAILABLE",
                        message=(
                            "Managed provenance is not qualified for this exact "
                            "workflow input use."
                        ),
                        source="input_registry",
                        path="input_selections",
                    )
                ]
            )
        if availability.execution != "available":
            try:
                adapter.schema()
            except Exception:
                return Result.failure([_schema_unavailable_issue()])
            result = self._validation_service.validate_adapter(
                validation_adapter,
                validation_inputs,
            )
            if result.is_failure:
                return Result.failure(result.issues)
            return Result.success(None, issues=result.issues)

        if reference_evidence is None:
            before_result = self._build_identity_provider.capture_executable(
                workflow_id
            )
        else:
            before_result = self._build_identity_provider.capture_resolved_executable(
                validation_adapter
            )
        if before_result.is_failure or before_result.value is None:
            return Result.failure([_build_unavailable_issue()])

        try:
            schema = adapter.schema()
        except Exception:
            return Result.failure([_schema_unavailable_issue()])

        held_leaves: list[tuple[int, str, InputFileAccess, InputFileRevision]] = []
        generation_watches = ExitStack()
        observers = []
        try:
            refusal = self._bind_selected_files(
                validation_adapter,
                validation_inputs,
                project_sample_selection,
                input_file_revision_selections,
                held_leaves,
            )
            if refusal is not None:
                return refusal
            observers = [
                generation_watches.enter_context(
                    watch_leaf_generation(Path(candidate).parent, Path(candidate).name)
                )
                for _descriptor, candidate, _access, _revision in held_leaves
            ]
            validation_result = self._validation_service.validate_adapter(
                validation_adapter,
                validation_inputs,
            )
            if any(observer.changed() for observer in observers):
                return _input_binding_refusal()
            if validation_result.is_failure:
                return Result.failure(validation_result.issues)

            input_use_binding_plan: InputUseBindingPlan | None = None
            if project_sample_selection is not None and declares_input_uses:
                if not isinstance(validation_adapter, InputUseDeclaringAdapter):
                    return Result.failure([_input_use_contract_unavailable_issue()])
                try:
                    declaration_result = validation_adapter.declare_input_uses(
                        validation_inputs,
                        validation_result.value,
                    )
                except Exception:
                    return Result.failure([_input_use_contract_unavailable_issue()])
                if (
                    not isinstance(declaration_result, Result)
                    or declaration_result.is_failure
                    or not isinstance(
                        declaration_result.value,
                        AdapterInputUseContract,
                    )
                ):
                    return Result.failure([_input_use_contract_unavailable_issue()])
                try:
                    input_use_binding_plan = build_input_use_binding_plan(
                        project_id=project_sample_selection.project_id,
                        workflow_id=workflow_id,
                        contract=declaration_result.value,
                        selections=input_file_revision_selections,
                    )
                except (TypeError, ValueError):
                    return Result.failure(
                        [
                            Issue(
                                code="INPUT_BINDING_SELECTION_INVALID",
                                message=(
                                    "The selected input revisions do not match the "
                                    "exact workflow input-use contract."
                                ),
                                source="input_registry",
                                path="input_selections",
                            )
                        ]
                    )

            # A legacy declaration can describe transitional uses without a
            # locator. Each selected revision, however, needs its verified FD.
            if len(held_leaves) != len(input_file_revision_selections):
                return _input_binding_refusal()

            if reference_evidence is None:
                after_result = self._build_identity_provider.capture_executable(
                    workflow_id
                )
            else:
                after_result = (
                    self._build_identity_provider.capture_resolved_executable(
                        validation_adapter
                    )
                )
            if after_result.is_failure or after_result.value is None:
                return Result.failure([_build_unavailable_issue()])
            if not before_result.value.matches(after_result.value):
                return Result.failure(
                    [
                        Issue(
                            code="VALIDATION_WORKFLOW_BUILD_CHANGED",
                            message="Workflow source changed during validation; validate again.",
                            source="workflow_build_identity",
                            path="workflow",
                        )
                    ]
                )

            if held_leaves and not self._selected_files_still_match(held_leaves):
                return _input_binding_refusal()
            if any(observer.changed() for observer in observers):
                return _input_binding_refusal()

            try:
                canonical_payload = canonical_workflow_inputs_json(inputs)
                now = _now_utc(self._clock)
                snapshot = ValidatedInputSnapshot(
                    snapshot_id=self._snapshot_id_factory(),
                    workflow_id=validation_adapter.metadata.workflow_id,
                    adapter_version=validation_adapter.metadata.version,
                    schema_version=schema.schema_version,
                    schema_dialect=schema.schema_dialect,
                    workflow_build_identity=after_result.value,
                    canonical_payload=canonical_payload,
                    payload_digest_scheme=PAYLOAD_DIGEST_SCHEME,
                    payload_digest=build_workflow_inputs_digest(canonical_payload),
                    validation_outcome=VALIDATION_EVIDENCE_OUTCOME,
                    validation_issue_codes=tuple(
                        issue.code for issue in validation_result.issues
                    ),
                    validated_at=now,
                    expires_at=now + self._snapshot_ttl,
                )
                persist_arguments: dict[str, object] = {
                    "project_sample_selection": project_sample_selection,
                    "reference_binding": reference_evidence,
                }
                if input_use_binding_plan is not None:
                    persist_arguments["input_use_binding_plan"] = input_use_binding_plan
                if experiment_revision_id is not None:
                    persist_arguments["experiment_revision_id"] = experiment_revision_id
                persisted = self._repository.create_validated_input_snapshot(
                    snapshot,
                    **persist_arguments,
                )
            except CatalogError as exc:
                return Result.failure(
                    [
                        Issue(
                            code=exc.code,
                            message=exc.message,
                            path="experiment_revision_id",
                            source="experiment_catalog",
                        )
                    ]
                )
            except ProjectSampleSelectionError:
                return Result.failure(
                    [
                        Issue(
                            code="DATA_BINDING_SELECTION_INVALID",
                            message=(
                                "The selected Project or Sample revisions are not "
                                "eligible for a new validation snapshot."
                            ),
                            source="data_registry",
                            path="project_id",
                        )
                    ]
                )
            except InputBindingSelectionError:
                return Result.failure(
                    [
                        Issue(
                            code="INPUT_BINDING_SELECTION_INVALID",
                            message=(
                                "The selected input revisions are not eligible for "
                                "this validation snapshot."
                            ),
                            source="input_registry",
                            path="input_selections",
                        )
                    ]
                )
            except ReferenceBindingSelectionError:
                return Result.failure(
                    [
                        Issue(
                            code="REFERENCE_PROFILE_STALE",
                            message="The selected Reference Profile revision is stale.",
                            source="reference_profile",
                            path="reference_profile_revision_id",
                        )
                    ]
                )
            except Exception:
                return Result.failure(
                    [
                        Issue(
                            code="VALIDATED_SNAPSHOT_PERSISTENCE_FAILED",
                            message="Validated inputs could not be saved. Validate again.",
                            source="persistence",
                            path="inputs",
                        )
                    ]
                )
            return Result.success(persisted, issues=validation_result.issues)
        finally:
            generation_watches.close()
            for descriptor, _path, _access, _revision in held_leaves:
                os.close(descriptor)

    def _bind_selected_files(
        self,
        adapter: WorkflowAdapter,
        inputs: WorkflowInputs,
        project_sample_selection: ProjectSampleSelection | None,
        selections: tuple[InputFileRevisionSelection, ...],
        held_leaves: list[tuple[int, str, InputFileAccess, InputFileRevision]],
    ) -> Result[ValidatedInputSnapshot | None] | None:
        """Open each selected revision and require the validated path to be that leaf."""

        locator = getattr(adapter, "locate_managed_input_path", None)
        if not selections or not callable(locator):
            return None
        if (
            project_sample_selection is None
            or self._input_registry is None
            or self._storage_pool_config_path is None
        ):
            return _input_binding_refusal()
        try:
            config = load_private_storage_pool_config(self._storage_pool_config_path)
        except (OSError, TypeError, ValueError):
            return _input_binding_refusal()
        registry = self._input_registry
        project_id = project_sample_selection.project_id
        for selection in selections:
            revision_ids = selection.input_file_revision_ids
            if len(revision_ids) != 1:
                return _input_binding_refusal()
            try:
                revision = registry.get_input_file_revision(revision_ids[0])
                input_file = registry.get_input_file(revision.input_file_id)
                pool = registry.get_storage_pool(revision.storage_pool_id)
            except (AttributeError, LookupError, TypeError, ValueError):
                return _input_binding_refusal()
            if (
                not isinstance(revision, InputFileRevision)
                or not isinstance(input_file, InputFile)
                or revision.project_id != project_id
                or input_file.project_id != project_id
                or input_file.archived_at is not None
                or getattr(pool, "archived_at", None) is not None
            ):
                return _input_binding_refusal()
            try:
                candidate = locator(
                    inputs,
                    key=selection.input_use_key,
                    occurrence=selection.occurrence,
                )
            except Exception:
                return _input_binding_refusal()
            try:
                access = InputFileAccess.from_config(config, pool.config_key)
                descriptor = access.bind_candidate(revision, candidate)
            except InputFileAccessError:
                return _input_binding_refusal()
            held_leaves.append((descriptor, candidate, access, revision))
        return None

    def _selected_files_still_match(
        self,
        held_leaves: list[tuple[int, str, InputFileAccess, InputFileRevision]],
    ) -> bool:
        """Reject a leaf replaced after it was opened and before the snapshot is stored."""

        for descriptor, candidate, access, revision in held_leaves:
            try:
                info = os.fstat(descriptor)
                access.candidate_still_matches(revision, candidate, info)
            except (InputFileAccessError, OSError):
                return False
        return True

    def get_validated_input_binding(
        self,
        snapshot_id: str,
    ) -> ProjectSampleBinding:
        """Return the safe immutable binding frozen with one snapshot."""
        return self._repository.get_validated_input_binding(snapshot_id)

    def get_validated_input_use_binding(
        self,
        snapshot_id: str,
    ) -> InputUseBindingEnvelope:
        """Return the safe immutable input-use evidence frozen with a snapshot."""
        return self._repository.get_validated_input_use_binding(snapshot_id)

    def get_validated_reference_binding(self, snapshot_id: str):
        """Return path-free exact Reference Profile evidence for one snapshot."""
        return self._repository.get_validated_reference_binding(snapshot_id)

    def get_validated_experiment_binding(self, snapshot_id: str):
        """Return the experiment revision frozen with one snapshot, if any."""
        return self._repository.get_validated_experiment_binding(snapshot_id)

    def get_validated_reference_summary(
        self,
        snapshot_id: str,
    ) -> ReferenceProfileRevisionSummary | None:
        """Project path-free catalog metadata for exact snapshot evidence."""
        binding = self._repository.get_validated_reference_binding(snapshot_id)
        if binding is None:
            return None
        if self._reference_profile_catalog is None:
            raise ValueError("Reference Profile service is unavailable")
        summary = self._reference_profile_catalog.get_revision_summary(
            binding.revision_id
        )
        if (
            summary.profile_id != binding.profile_id
            or summary.public_identity_sha256 != binding.revision_public_identity_sha256
        ):
            raise ValueError("Reference Profile snapshot evidence differs")
        return summary


class ValidatedRunCreationService:
    """Create one durable run from a server-owned successful validation."""

    def __init__(
        self,
        *,
        run_service: RunService,
        build_identity_provider: WorkflowBuildIdentityProvider,
        reference_profile_binding_service: ReferenceProfileBindingService | None = None,
        clock: Callable[[], datetime] | None = None,
    ) -> None:
        if not isinstance(run_service, RunService):
            raise ValueError("run_service must be a RunService")
        provider_registry = getattr(
            build_identity_provider,
            "registry",
            run_service.registry,
        )
        if provider_registry is not run_service.registry:
            raise ValueError(
                "build_identity_provider registry must match run_service registry"
            )
        self._run_service = run_service
        self._build_identity_provider = build_identity_provider
        self._reference_profile_binding_service = reference_profile_binding_service
        self._clock = clock or (lambda: datetime.now(timezone.utc))

    def create_run(
        self,
        workflow_id: str,
        snapshot_id: str,
        *,
        tags: Mapping[str, str] | None = None,
        requested_by_user_id: str | None = None,
        security_audit_actor: AuthenticatedPrincipal | None = None,
        peri_authorization: PeriRunAuthorization | None = None,
    ) -> ValidatedSnapshotRunCreation:
        """Consume a snapshot once; identical retries return its canonical run."""
        try:
            snapshot = self._run_service.snapshot_for_consumption(snapshot_id)
        except KeyError:
            raise ValidatedSnapshotNotFoundError from None
        except (TypeError, ValueError):
            raise ValidatedSnapshotDataInvalidError from None
        if snapshot.workflow_id != workflow_id:
            raise ValidatedSnapshotNotFoundError

        now = _now_utc(self._clock)
        if snapshot.consumed_run_id is not None:
            expected_identity = snapshot.workflow_build_identity
        else:
            if now >= snapshot.expires_at:
                raise ValidatedSnapshotExpiredError
            try:
                adapter = self._run_service.registry.get(workflow_id)
            except (KeyError, ValueError):
                raise ValidatedSnapshotExecutionUnavailableError from None
            if (
                resolve_workflow_availability(
                    adapter,
                    registry=self._run_service.registry,
                ).execution
                != "available"
            ):
                raise ValidatedSnapshotExecutionUnavailableError
            reference_binding = self._run_service.get_validated_reference_binding(
                snapshot_id
            )
            resolved_build_adapter = adapter
            if declares_reference_binding(adapter):
                if (
                    reference_binding is None
                    or self._reference_profile_binding_service is None
                ):
                    raise ValidatedSnapshotExecutionUnavailableError
                reference_result = (
                    self._reference_profile_binding_service.resolve_evidence(
                        reference_binding,
                        snapshot.to_workflow_inputs(),
                        require_enabled=True,
                    )
                )
                if reference_result.is_failure or reference_result.value is None:
                    if any(
                        issue.code
                        in {
                            "REFERENCE_PROFILE_STALE",
                            "REFERENCE_PROFILE_IDENTITY_MISMATCH",
                        }
                        for issue in reference_result.issues
                    ):
                        raise ValidatedSnapshotStaleError
                    raise ValidatedSnapshotExecutionUnavailableError
                resolved_build_adapter = cast(
                    WorkflowAdapter,
                    reference_result.value.bound_reference.adapter,
                )
            elif reference_binding is not None:
                raise ValidatedSnapshotExecutionUnavailableError
            if reference_binding is None:
                identity_result = self._build_identity_provider.capture_executable(
                    workflow_id
                )
            else:
                identity_result = (
                    self._build_identity_provider.capture_resolved_executable(
                        resolved_build_adapter
                    )
                )
            if identity_result.is_failure or identity_result.value is None:
                raise ValidatedSnapshotBuildUnavailableError
            if not snapshot.workflow_build_identity.matches(identity_result.value):
                raise ValidatedSnapshotStaleError
            expected_identity = identity_result.value

        try:
            return self._run_service.create_run_from_validated_snapshot(
                workflow_id,
                snapshot_id,
                expected_build_identity=expected_identity,
                consumed_at=now,
                tags=tags,
                requested_by_user_id=requested_by_user_id,
                security_audit_actor=security_audit_actor,
                peri_authorization=peri_authorization,
            )
        except KeyError:
            raise ValidatedSnapshotNotFoundError from None
        except RepositoryExpiredError:
            raise ValidatedSnapshotExpiredError from None
        except RepositoryBuildMismatchError:
            raise ValidatedSnapshotStaleError from None
        except RepositoryReplayConflictError:
            raise ValidatedSnapshotReplayConflictError from None
        except ReferenceBindingSelectionError:
            raise ValidatedSnapshotExecutionUnavailableError from None
        except (TypeError, ValueError):
            raise ValidatedSnapshotDataInvalidError from None
