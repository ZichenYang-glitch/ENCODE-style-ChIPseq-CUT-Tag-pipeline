"""HTTP contract for sealed track reads."""

from __future__ import annotations

from dataclasses import replace
from datetime import datetime, timedelta, timezone
from hashlib import sha256
import json
from pathlib import Path
import sqlite3
import sys
from types import SimpleNamespace

import pytest

pytest.importorskip("fastapi")

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from api_test_client import ApiTestClient  # noqa: E402
from conftest import (  # noqa: E402
    TEST_AUTH_PASSWORD_HASH,
    TEST_AUTH_USER_ID,
    seed_test_authentication,
)
from encode_pipeline.api.main import create_app  # noqa: E402
from encode_pipeline.cli.app import main as helixweave  # noqa: E402
from encode_pipeline.persistence.archived_tracks import (  # noqa: E402
    ArchiveRepository,
)
from encode_pipeline.persistence.database import create_session_factory  # noqa: E402
from encode_pipeline.persistence.models import (  # noqa: E402
    ExperimentRevisionRow,
    ExperimentRow,
    RegisteredResultRevisionRow,
    RegisteredResultRow,
    RunExperimentBindingRow,
    RunProjectBindingRow,
    RunRow,
    StoragePoolRow,
)
from encode_pipeline.platform.archived_tracks import ArchiveStoreError, CHUNK_BYTES  # noqa: E402
from encode_pipeline.platform.experiment_catalog import (  # noqa: E402
    EXPERIMENT_REVISION_PAYLOAD_DIGEST_SCHEME,
)
from encode_pipeline.platform.registered_results import (  # noqa: E402
    REVISION_DIGEST_SCHEME,
)
from encode_pipeline.services.archive_objects import ArchiveObjects, ArchiveReader  # noqa: E402
from encode_pipeline.platform.security_audit import (  # noqa: E402
    AuditResourceKind,
    build_audit_resource,
)
from encode_pipeline.platform.authentication import (  # noqa: E402
    AuthenticatedPrincipal,
    UserAccount,
    UserRole,
    UserStatus,
)
from encode_pipeline.services.archived_tracks import (  # noqa: E402
    ArchivedTrackService,
    SqlArchiveReadGate,
)
from encode_pipeline.services.authentication import (  # noqa: E402
    SessionSecrets,
    new_session_record,
)
from encode_pipeline.services.authentication_service import (  # noqa: E402
    AuthenticationActor,
)
from encode_pipeline.services.data_registry import DataRegistryService  # noqa: E402
from encode_pipeline.workers.settings import ARCHIVE_ROOT_ENV  # noqa: E402


_HEX = "ab" * 32
_GEN = "artifactgen-" + "a" * 64
_REV = "artifactrev-" + "b" * 64
_EXPERIMENT = "exp_" + "a" * 32
_REVISION = "expr_" + "b" * 32
_OTHER_EXPERIMENT = "exp_" + "c" * 32
_OTHER_REVISION = "expr_" + "d" * 32
_RESULT = "rreg_" + "1" * 32
_RESULT_REVISION = "rrev_" + "2" * 32
_OTHER_RESULT = "rreg_" + "3" * 32
_OTHER_RESULT_REVISION = "rrev_" + "4" * 32
_POOL = "stgp_" + "5" * 32
_RUN = "run-archive-v1"
_V1 = "aver_" + "1" * 32
_V2 = "aver_" + "2" * 32
_V_UNBOUND = "aver_" + "3" * 32
_V_REGISTERED = "aver_" + "4" * 32
_V_FOREIGN = "aver_" + "5" * 32
_V_PAIR = "aver_" + "6" * 32
_V_LIST = "aver_" + "7" * 32
_SECRET_PATH = "pool/secret-signal.bw"
_SECRET_SHA = "cd" * 32


class _Member:
    def __init__(self, path: Path, payload: bytes) -> None:
        path.write_bytes(payload)
        self.path = path
        self.size_bytes = len(payload)
        self.sha256 = sha256(payload).hexdigest()


class _Reader:
    def __init__(self, payload: bytes) -> None:
        self._payload = payload
        self.reads: list[tuple[int, int]] = []

    def read(self, start: int, end: int) -> bytes:
        self.reads.append((start, end))
        return self._payload[start:end]

    def close(self) -> None:
        return None

    def __enter__(self) -> "_Reader":
        return self

    def __exit__(self, *_args: object) -> bool:
        self.close()
        return False


class _Objects:
    def __init__(self) -> None:
        self.readers: list[_Reader] = []
        self.attempts: list[_Member] = []

    def open_member(self, member: _Member) -> _Reader:
        self.attempts.append(member)
        if not member.path.is_file():
            raise ArchiveStoreError("archive_offline")
        payload = member.path.read_bytes()
        if (
            len(payload) != member.size_bytes
            or sha256(payload).hexdigest() != member.sha256
        ):
            raise ArchiveStoreError("archive_integrity")
        reader = _Reader(payload)
        self.readers.append(reader)
        return reader


class _Repository:
    def __init__(self) -> None:
        self.rows: list[SimpleNamespace] = []

    def list_versions(self, project_id, experiment_id, *, limit, offset):
        matched = [
            row
            for row in self.rows
            if row.project_id == project_id and row.experiment_id == experiment_id
        ]
        matched.sort(
            key=lambda row: (row.track_key, -row.version_number, row.archive_version_id)
        )
        page = matched[offset : offset + limit]
        next_offset = offset + limit if offset + limit < len(matched) else None
        return page, next_offset

    def get_version(self, project_id, experiment_id, archive_version_id):
        for row in self.rows:
            if (
                row.project_id == project_id
                and row.experiment_id == experiment_id
                and row.archive_version_id == archive_version_id
            ):
                return row
        raise ArchiveStoreError("archive_version_not_found")


def _version(
    *,
    archive_version_id: str,
    project_id: str,
    experiment_id: str,
    experiment_revision_id: str,
    version_number: int,
    source: dict,
    members: dict,
    display_name: str = "signal.bw",
    track_type: str = "bigwig",
    assembly: str = "hg38",
    has_index: bool | None = None,
) -> SimpleNamespace:
    return SimpleNamespace(
        archive_version_id=archive_version_id,
        project_id=project_id,
        experiment_id=experiment_id,
        experiment_revision_id=experiment_revision_id,
        track_key="signal",
        version_number=version_number,
        display_name=display_name,
        assembly=assembly,
        track_type=track_type,
        source=source,
        members=members,
        has_index=has_index,
    )


@pytest.fixture
def app(tmp_path, monkeypatch):
    monkeypatch.setenv(ARCHIVE_ROOT_ENV, str(tmp_path / "archive"))
    application = create_app(
        database_url=f"sqlite:///{tmp_path / 'platform.db'}",
        workspace_root=tmp_path / "workspaces",
    )
    yield application
    application.state.run_queue.close()
    application.state.persistence.close()


@pytest.fixture
def seeded_app(app):
    seed_test_authentication(app)
    return app


def _registry(app) -> DataRegistryService:
    return DataRegistryService(
        repository=app.state.persistence.data_registry_repository
    )


def _now() -> datetime:
    return datetime.now(timezone.utc)


def _install(app, tmp_path: Path, *, run_digest: str = "a" * 64):
    project = _registry(app).create_project("Archive project")
    other = _registry(app).create_project("Other project")
    moment = _now()
    factory = create_session_factory(app.state.persistence.engine)

    def _commit(*rows) -> None:
        with factory() as session:
            session.add_all(rows)
            session.commit()

    _commit(
        ExperimentRow(
            experiment_id=_EXPERIMENT,
            project_id=project.project_id,
            stable_key="histone",
            created_at=moment,
        ),
        ExperimentRow(
            experiment_id=_OTHER_EXPERIMENT,
            project_id=other.project_id,
            stable_key="histone",
            created_at=moment,
        ),
    )
    _commit(
        ExperimentRevisionRow(
            experiment_revision_id=_REVISION,
            experiment_id=_EXPERIMENT,
            project_id=project.project_id,
            revision_number=1,
            canonical_payload="{}",
            payload_digest_scheme="sha256-framed-experiment-revision-payload-v1",
            payload_digest="a" * 64,
            created_at=moment,
        ),
        ExperimentRevisionRow(
            experiment_revision_id=_OTHER_REVISION,
            experiment_id=_OTHER_EXPERIMENT,
            project_id=other.project_id,
            revision_number=1,
            canonical_payload="{}",
            payload_digest_scheme="sha256-framed-experiment-revision-payload-v1",
            payload_digest="b" * 64,
            created_at=moment,
        ),
    )
    _commit(
        RunRow(
            run_id=_RUN,
            workflow_id="chipseq",
            inputs={},
            status="succeeded",
            created_at=moment,
            updated_at=moment,
            tags={},
        )
    )
    _commit(
        RunExperimentBindingRow(
            run_id=_RUN,
            experiment_revision_id=_REVISION,
            payload_digest=run_digest,
        ),
        RunProjectBindingRow(
            run_id=_RUN,
            project_id=project.project_id,
            binding_mode="bound_v1",
            provenance="resolved",
            workflow_inputs_digest="f" * 64,
            binding_digest_scheme="sha256-framed-project-sample-binding-v1",
            binding_digest="1" * 64,
            created_at=moment,
        ),
        StoragePoolRow(
            storage_pool_id=_POOL,
            config_key="archive-test-pool",
            display_name="Archive test pool",
            created_at=moment,
        ),
        RegisteredResultRow(
            result_id=_RESULT,
            project_id=project.project_id,
            stable_key="registered-signal",
            created_at=moment,
        ),
        RegisteredResultRow(
            result_id=_OTHER_RESULT,
            project_id=other.project_id,
            stable_key="registered-signal",
            created_at=moment,
        ),
    )
    _commit(
        RegisteredResultRevisionRow(
            result_revision_id=_RESULT_REVISION,
            result_id=_RESULT,
            revision_number=1,
            canonical_payload="{}",
            digest_scheme="sha256-framed-registered-result-revision-v1",
            revision_digest="d" * 64,
            created_at=moment,
            storage_pool_id=_POOL,
            relative_path=_SECRET_PATH,
            size_bytes=4,
            content_sha256=sha256(b"reg!").hexdigest(),
        ),
        RegisteredResultRevisionRow(
            result_revision_id=_OTHER_RESULT_REVISION,
            result_id=_OTHER_RESULT,
            revision_number=1,
            canonical_payload="{}",
            digest_scheme="sha256-framed-registered-result-revision-v1",
            revision_digest="e" * 64,
            created_at=moment,
            storage_pool_id=_POOL,
            relative_path=_SECRET_PATH,
            size_bytes=4,
            content_sha256=_SECRET_SHA,
        ),
    )
    objects = _Objects()
    repository = _Repository()
    v1 = _Member(tmp_path / "v1.bw", b"0123456789abcdef")
    v2 = _Member(tmp_path / "v2.bw", b"fedcba9876543210")
    registered = _Member(tmp_path / "registered.bw", b"reg!")
    index = _Member(tmp_path / "pairs.tbi", b"idx-window")
    data = _Member(tmp_path / "pairs.bed", b"data-win")
    run_source = {
        "kind": "run",
        "run_id": _RUN,
        "artifact_id": "signal",
        "generation": _GEN,
        "revision": _REV,
        "path": "/var/archive/secret.bw",
        "sha256": _SECRET_SHA,
    }
    repository.rows.extend(
        [
            _version(
                archive_version_id=_V1,
                project_id=project.project_id,
                experiment_id=_EXPERIMENT,
                experiment_revision_id=_REVISION,
                version_number=1,
                source=run_source,
                members={"data": v1},
                assembly="GRCh38",
            ),
            _version(
                archive_version_id=_V2,
                project_id=project.project_id,
                experiment_id=_EXPERIMENT,
                experiment_revision_id=_REVISION,
                version_number=2,
                source=dict(run_source),
                members={"data": v2},
            ),
            _version(
                archive_version_id=_V_UNBOUND,
                project_id=project.project_id,
                experiment_id=_EXPERIMENT,
                experiment_revision_id=_REVISION,
                version_number=3,
                source={
                    **run_source,
                    "run_id": "run-not-bound",
                },
                members={"data": v2},
            ),
            _version(
                archive_version_id=_V_REGISTERED,
                project_id=project.project_id,
                experiment_id=_EXPERIMENT,
                experiment_revision_id=_REVISION,
                version_number=4,
                source={
                    "kind": "registered",
                    "result_id": _RESULT,
                    "result_revision_id": _RESULT_REVISION,
                    "relative_path": _SECRET_PATH,
                },
                members={"data": registered},
                display_name="registered.bw",
            ),
            _version(
                archive_version_id=_V_FOREIGN,
                project_id=project.project_id,
                experiment_id=_EXPERIMENT,
                experiment_revision_id=_REVISION,
                version_number=5,
                source={
                    "kind": "registered",
                    "result_id": _OTHER_RESULT,
                    "result_revision_id": _OTHER_RESULT_REVISION,
                },
                members={"data": registered},
            ),
            _version(
                archive_version_id=_V_PAIR,
                project_id=project.project_id,
                experiment_id=_EXPERIMENT,
                experiment_revision_id=_REVISION,
                version_number=6,
                source={
                    **run_source,
                    "index_artifact_id": "signalIndex",
                    "index_generation": _GEN,
                    "index_revision": _REV,
                },
                members={"data": data, "index": index},
                display_name="pairs.bedpe",
                track_type="longrange",
            ),
            _version(
                archive_version_id=_V_LIST,
                project_id=project.project_id,
                experiment_id=_EXPERIMENT,
                experiment_revision_id=_REVISION,
                version_number=7,
                source=dict(run_source),
                members={},
                has_index=False,
            ),
        ]
    )
    app.state.archived_track_service = ArchivedTrackService(
        repository=repository,
        objects=objects,
        authentication=app.state.authentication_repository,
        access=SqlArchiveReadGate(factory),
    )
    return SimpleNamespace(
        project=project,
        other=other,
        objects=objects,
        repository=repository,
        v1=v1,
        v2=v2,
        data=data,
        index=index,
    )


def _collection(world) -> str:
    project_id = world.project.project_id
    return (
        "/api/v1/catalog/projects/"
        f"{project_id}/experiments/{_EXPERIMENT}/archived-tracks"
    )


def _content(world, archive_version_id: str, index: bool = False) -> str:
    suffix = "/content.tbi" if index else "/content"
    return f"{_collection(world)}/{archive_version_id}{suffix}"


def _member_session(app):
    repository = app.state.authentication_repository
    moment = _now()
    account = UserAccount(
        user_id="usr_" + "1" * 32,
        username="archive-member",
        role=UserRole.MEMBER,
        status=UserStatus.ENABLED,
        password_hash=TEST_AUTH_PASSWORD_HASH,
        created_at=moment,
        updated_at=moment,
        password_changed_at=moment,
    )
    repository.create_account(account)
    token = "c" * 43
    csrf = "d" * 43
    repository.create_session(
        new_session_record(
            user_id=account.user_id,
            secrets=SessionSecrets._from_generated(token, csrf),
            created_at=moment,
            lifetime=timedelta(hours=8),
        )
    )
    return account, (token, csrf)


def _no_store(response) -> None:
    assert response.headers["cache-control"] == "private, no-store"


def _success_downloads(app) -> tuple:
    return tuple(
        event
        for event in app.state.authentication_repository.list_security_audit_events(
            limit=100
        )
        if event.action.value == "registered_result.download"
        and event.outcome.value == "succeeded"
    )


def _assert_download_target(
    event, project_id: str, result_id: str, revision_id: str
) -> None:
    expected = build_audit_resource(
        AuditResourceKind.REGISTERED_RESULT,
        project_id,
        result_id,
        revision_id,
    )
    assert event.resource.kind == expected.kind
    assert event.resource.resource_id == expected.resource_id
    assert result_id not in event.resource.resource_id
    assert _SECRET_PATH not in event.resource.resource_id


def _redacted(response, *secrets: str) -> None:
    text = response.text
    for secret in secrets:
        assert secret not in text


def test_unconfigured_store_and_missing_session_fail_closed(seeded_app) -> None:
    project = _registry(seeded_app).create_project("Visible project")
    missing = "prj_" + "9" * 32
    experiment = "exp_" + "9" * 32
    present = (
        "/api/v1/catalog/projects/"
        f"{project.project_id}/experiments/{experiment}/archived-tracks"
    )
    absent = (
        f"/api/v1/catalog/projects/{missing}/experiments/{experiment}/archived-tracks"
    )
    factory = create_session_factory(seeded_app.state.persistence.engine)
    seeded_app.state.archived_track_service = ArchivedTrackService(
        repository=None,
        objects=None,
        authentication=seeded_app.state.authentication_repository,
        access=SqlArchiveReadGate(factory),
    )
    with ApiTestClient(seeded_app) as client:
        offline = client.get(present)
        assert offline.status_code == 409
        assert offline.json()["issues"][0]["code"] == "archive_offline"
        _no_store(offline)
        assert project.project_id not in offline.text
        assert "items" not in offline.text
        unknown = client.get(absent)
        assert unknown.status_code == 409
        assert unknown.json()["issues"][0]["code"] == "archive_offline"
        seeded_app.state.test_auth_tokens = None
        anonymous = client.get(present)
        assert anonymous.status_code == 401
        assert anonymous.json()["issues"][0]["code"] == "AUTHENTICATION_REQUIRED"
        _no_store(anonymous)


def test_setup_required_does_not_serve_bytes(app) -> None:
    url = (
        "/api/v1/catalog/projects/prj_"
        + "9" * 32
        + "/experiments/exp_"
        + "9" * 32
        + "/archived-tracks/"
        + _V1
        + "/content"
    )
    with ApiTestClient(app) as client:
        response = client.get(url)
    assert response.status_code == 503
    assert response.json()["issues"][0]["code"] == "SETUP_REQUIRED"
    _no_store(response)


def test_inconsistent_run_snapshot_cannot_read_its_sealed_content(seeded_app, tmp_path):
    world = _install(seeded_app, tmp_path, run_digest="c" * 64)
    with ApiTestClient(seeded_app) as client:
        response = client.get(_content(world, _V1))
        assert response.status_code == 404
        assert response.json()["issues"][0]["code"] == "archive_version_not_found"
        _no_store(response)


def test_exact_version_ranges_and_same_size_replacement(seeded_app, tmp_path) -> None:
    world = _install(seeded_app, tmp_path)
    with ApiTestClient(seeded_app) as client:
        listed = client.get(_collection(world))
        assert listed.status_code == 200, listed.text
        _no_store(listed)
        body = listed.json()
        assert [item["archive_version_id"] for item in body["items"]] == [
            _V_LIST,
            _V_PAIR,
            _V_REGISTERED,
            _V2,
            _V1,
        ]
        assert body["next_offset"] is None
        first = next(
            item for item in body["items"] if item["archive_version_id"] == _V1
        )
        assert first["version_number"] == 1
        assert first["display_name"] == "signal.bw"
        assert first["assembly"] == "hg38"
        assert first["track_type"] == "bigwig"
        assert first["has_index"] is False
        listed_only = body["items"][0]
        assert listed_only["archive_version_id"] == _V_LIST
        assert listed_only["has_index"] is False
        assert first["source"] == {
            "kind": "run",
            "run_id": _RUN,
            "artifact_id": "signal",
            "generation": _GEN,
            "revision": _REV,
        }
        _redacted(listed, "/var/archive", _SECRET_SHA, _SECRET_PATH)
        detail = client.get(f"{_collection(world)}/{_V1}")
        assert detail.status_code == 200
        assert detail.json() == first
        _no_store(detail)
        page = client.get(_collection(world), params={"limit": 1, "offset": 1})
        assert page.status_code == 200
        assert page.json()["items"][0]["archive_version_id"] == _V_PAIR
        assert page.json()["next_offset"] == 2
        past_end = client.get(_collection(world), params={"offset": 2**63})
        assert past_end.json() == {"items": [], "next_offset": None}
        invalid = client.get(_collection(world), params={"limit": 101})
        assert invalid.status_code == 400
        assert invalid.json()["issues"][0]["code"] == "archive_invalid"
        _no_store(invalid)
        assert "101" not in invalid.text

        v1 = client.get(_content(world, _V1))
        v2 = client.get(_content(world, _V2))
        assert v1.status_code == 200
        assert v2.status_code == 200
        assert v1.content == b"0123456789abcdef"
        assert v2.content == b"fedcba9876543210"
        assert v1.headers["accept-ranges"] == "bytes"
        assert v1.headers["content-length"] == "16"
        _no_store(v1)
        window = client.get(_content(world, _V1), headers={"Range": "bytes=0-3"})
        assert window.status_code == 206
        assert window.content == b"0123"
        assert window.headers["content-range"] == "bytes 0-3/16"
        assert world.objects.readers[-1].reads == [(0, 4)]
        suffix = client.get(_content(world, _V2), headers={"Range": "bytes=-4"})
        assert suffix.status_code == 206
        assert suffix.content == b"3210"
        assert suffix.headers["content-range"] == "bytes 12-15/16"
        missing = client.get(
            _content(world, _V1),
            headers={"Range": "bytes=20-30"},
        )
        assert missing.status_code == 416
        assert missing.content == b""
        assert missing.headers["content-range"] == "bytes */16"
        _no_store(missing)
        multi = client.get(
            _content(world, _V1),
            headers={"Range": "bytes=0-1,2-3"},
        )
        assert multi.status_code == 416
        repeated = client.get(
            _content(world, _V1),
            headers={"Range": "bytes=0-1", "range": "bytes=2-3"},
        )
        assert repeated.status_code == 416
        assert repeated.content == b""
        assert repeated.headers["content-range"] == "bytes */16"
        assert repeated.headers["content-length"] == "0"
        _no_store(repeated)
        large_suffix = client.get(
            _content(world, _V1), headers={"Range": "Bytes=-" + "9" * 4500}
        )
        assert large_suffix.status_code == 206
        assert large_suffix.content == v1.content
        assert large_suffix.headers["content-range"] == "bytes 0-15/16"
        head = client.request("HEAD", _content(world, _V1))
        assert head.status_code == 200
        assert head.content == b""
        assert head.headers["content-length"] == "16"
        assert world.objects.readers[-1].reads == []
        ranged_head = client.request(
            "HEAD",
            _content(world, _V1),
            headers={"Range": "bytes=0-3"},
        )
        assert ranged_head.status_code == 206
        assert ranged_head.content == b""
        assert ranged_head.headers["content-length"] == "4"
        for response in (v1, window, head, ranged_head, missing, repeated):
            assert response.headers["x-content-type-options"] == "nosniff"
            assert response.headers["accept-ranges"] == "bytes"
            assert "etag" not in response.headers
            assert "content-disposition" not in response.headers
            _no_store(response)

        world.v1.path.write_bytes(b"XXXXXXXXXXXXXXXX")
        replaced = client.get(_content(world, _V1))
        assert replaced.status_code == 409
        assert replaced.json()["issues"][0]["code"] == "archive_integrity"
        assert replaced.content != b"XXXXXXXXXXXXXXXX"
        assert b"XXXXXXXXXXXXXXXX" not in replaced.content
        _no_store(replaced)
        untouched = client.get(_content(world, _V2))
        assert untouched.status_code == 200
        assert untouched.content == b"fedcba9876543210"


def test_native_and_registered_reads_share_session_scope(seeded_app, tmp_path) -> None:
    world = _install(seeded_app, tmp_path)
    member, tokens = _member_session(seeded_app)
    with ApiTestClient(seeded_app) as client:
        seeded_app.state.test_auth_tokens = tokens
        run_bytes = client.get(_content(world, _V1))
        registered = client.get(_content(world, _V_REGISTERED))
        assert run_bytes.status_code == 200
        assert run_bytes.content == b"0123456789abcdef"
        assert registered.status_code == 200
        assert registered.content == b"reg!"
        _redacted(registered, _SECRET_PATH, _SECRET_SHA)
        downloads = _success_downloads(seeded_app)
        assert len(downloads) == 1
        assert downloads[0].actor_user_id == member.user_id
        _assert_download_target(
            downloads[0],
            world.project.project_id,
            _RESULT,
            _RESULT_REVISION,
        )
        head = client.request("HEAD", _content(world, _V_REGISTERED))
        assert head.status_code == 200
        assert head.content == b""
        assert len(_success_downloads(seeded_app)) == 1
        original_audit = (
            seeded_app.state.authentication_repository.record_security_audit
        )

        def _audit_unavailable(_event) -> None:
            raise RuntimeError("audit store unavailable")

        seeded_app.state.authentication_repository.record_security_audit = (  # type: ignore[method-assign]
            _audit_unavailable
        )
        withheld = client.get(_content(world, _V_REGISTERED))
        assert withheld.status_code == 500
        assert withheld.json()["issues"][0]["code"] == "INTERNAL_SERVER_ERROR"
        assert b"reg!" not in withheld.content
        assert "audit store" not in withheld.text
        _no_store(withheld)
        assert len(_success_downloads(seeded_app)) == 1
        seeded_app.state.authentication_repository.record_security_audit = (
            original_audit
        )
        unbound = client.get(_content(world, _V_UNBOUND))
        foreign = client.get(_content(world, _V_FOREIGN))
        assert unbound.status_code == 404
        assert foreign.status_code == 404
        assert unbound.json()["issues"][0]["code"] == "archive_version_not_found"
        assert foreign.json()["issues"][0]["code"] == "archive_version_not_found"
        assert world.v2 not in world.objects.attempts
        wrong_experiment = client.get(
            "/api/v1/catalog/projects/"
            f"{world.project.project_id}/experiments/{_OTHER_EXPERIMENT}"
            f"/archived-tracks/{_V1}/content"
        )
        assert wrong_experiment.status_code == 404
        _no_store(wrong_experiment)
        attempts = len(world.objects.attempts)
        wrong_project = client.get(
            _content(world, _V_REGISTERED).replace(
                world.project.project_id, world.other.project_id
            )
        )
        assert wrong_project.status_code == 404
        assert len(world.objects.attempts) == attempts
        _no_store(wrong_project)
        seeded_app.state.test_auth_tokens = ("a" * 43, "b" * 43)
        admin = client.get(_content(world, _V_REGISTERED))
        assert admin.status_code == 200

        resolve_session = seeded_app.state.authentication_service.resolve_session
        principal = AuthenticatedPrincipal(
            user_id=member.user_id,
            username="archive-member",
            role=UserRole.MEMBER,
        )
        admin_principal = AuthenticatedPrincipal.from_account(
            seeded_app.state.authentication_repository.get_account_by_id(
                TEST_AUTH_USER_ID
            )
        )
        seeded_app.state.account_administration_service.set_account_status(
            AuthenticationActor.for_principal(admin_principal),
            member.user_id,
            enabled=False,
        )
        seeded_app.state.authentication_service.resolve_session = (  # type: ignore[method-assign]
            lambda _token: principal
        )
        seeded_app.state.test_auth_tokens = tokens
        attempts = len(world.objects.attempts)
        downloads = len(_success_downloads(seeded_app))
        for url in (
            _content(world, _V1),
            _content(world, _V_REGISTERED),
            _content(world, _V_PAIR, index=True),
        ):
            disabled = client.get(url)
            assert disabled.status_code == 401
            assert disabled.json()["issues"][0]["code"] == "AUTHENTICATION_REQUIRED"
            _no_store(disabled)
        assert len(world.objects.attempts) == attempts
        assert len(_success_downloads(seeded_app)) == downloads

        seeded_app.state.authentication_service.resolve_session = resolve_session
        seeded_app.state.test_auth_tokens = ("a" * 43, "b" * 43)
        _registry(seeded_app).archive_project(world.project.project_id)
        archived = client.get(_collection(world))
        assert archived.status_code == 404
        assert archived.json()["issues"][0]["code"] == "archive_version_not_found"


@pytest.mark.parametrize("missing_role", ["index", "data"])
def test_index_and_data_stay_on_the_requested_version(
    seeded_app, tmp_path, missing_role
) -> None:
    world = _install(seeded_app, tmp_path)
    with ApiTestClient(seeded_app) as client:
        data = client.get(_content(world, _V_PAIR))
        index = client.get(_content(world, _V_PAIR, index=True))
        assert data.status_code == 200
        assert data.content == b"data-win"
        assert index.status_code == 200
        assert index.content == b"idx-window"
        assert data.content != index.content
        detail = client.get(f"{_collection(world)}/{_V_PAIR}")
        assert detail.json()["has_index"] is True
        assert detail.json()["track_type"] == "longrange"
        assert detail.json()["source"]["index_artifact_id"] == "signalIndex"
        bigwig_index = client.get(_content(world, _V1, index=True))
        assert bigwig_index.status_code == 404
        assert bigwig_index.content != b"0123456789abcdef"
        assert b"0123456789abcdef" not in bigwig_index.content
        _no_store(bigwig_index)
        getattr(world, missing_role).path.unlink()
        for index_url in (False, True):
            url = _content(world, _V_PAIR, index=index_url)
            missing = client.get(url, headers={"Range": "bytes=0-3"})
            assert missing.status_code == 409
            assert missing.json()["issues"][0]["code"] == "archive_offline"
            assert b"data-win" not in missing.content
            assert b"idx-window" not in missing.content
            _no_store(missing)
            head = client.request("HEAD", url)
            assert head.status_code == 409
            assert head.content == b""
            _no_store(head)
        other = client.get(_content(world, _V2))
        assert other.status_code == 200
        assert other.content == b"fedcba9876543210"


def test_registered_pair_audits_the_requested_member_and_checks_both_sources(
    seeded_app, tmp_path
) -> None:
    world = _install(seeded_app, tmp_path)
    project_id = world.project.project_id
    index_result = "rreg_" + "8" * 32
    index_revision = "rrev_" + "9" * 32
    factory = create_session_factory(seeded_app.state.persistence.engine)
    with factory.begin() as session:
        session.add(
            RegisteredResultRow(
                result_id=index_result,
                project_id=project_id,
                stable_key="pairs-index",
                created_at=_now(),
            )
        )
        session.flush()
        session.add(
            RegisteredResultRevisionRow(
                result_revision_id=index_revision,
                result_id=index_result,
                revision_number=1,
                canonical_payload="{}",
                digest_scheme=REVISION_DIGEST_SCHEME,
                revision_digest="e" * 64,
                created_at=_now(),
                storage_pool_id=_POOL,
                relative_path="pairs.tbi",
                size_bytes=world.index.size_bytes,
                content_sha256=world.index.sha256,
            )
        )
    pair = world.repository.get_version(project_id, _EXPERIMENT, _V_PAIR)
    registered = world.repository.get_version(project_id, _EXPERIMENT, _V_REGISTERED)
    pair.members["data"] = registered.members["data"]
    pair.source = {
        **registered.source,
        "index_result_id": index_result,
        "index_result_revision_id": index_revision,
    }
    member, tokens = _member_session(seeded_app)
    seeded_app.state.test_auth_tokens = tokens
    with ApiTestClient(seeded_app) as client:
        index = client.get(
            _content(world, _V_PAIR, index=True), headers={"Range": "bytes=0-2"}
        )
        assert index.status_code == 206
        assert index.content == b"idx"
        (audit,) = _success_downloads(seeded_app)
        assert audit.actor_user_id == member.user_id
        _assert_download_target(audit, project_id, index_result, index_revision)

        data = client.get(_content(world, _V_PAIR))
        assert data.status_code == 200
        assert data.content == b"reg!"
        (data_audit,) = [
            event
            for event in _success_downloads(seeded_app)
            if event.event_id != audit.event_id
        ]
        _assert_download_target(data_audit, project_id, _RESULT, _RESULT_REVISION)
        world.index.path.write_bytes(b"X" * world.index.size_bytes)
        for index_url in (False, True):
            changed = client.get(_content(world, _V_PAIR, index=index_url))
            assert changed.status_code == 409
            assert changed.json()["issues"][0]["code"] == "archive_integrity"
            _no_store(changed)

        # A foreign companion makes both roles invisible before any file is opened.
        pair.source.update(
            index_result_id=_OTHER_RESULT,
            index_result_revision_id=_OTHER_RESULT_REVISION,
        )
        attempts = list(world.objects.attempts)
        for index_url in (False, True):
            denied = client.get(_content(world, _V_PAIR, index=index_url))
            assert denied.status_code == 404
            assert denied.json()["issues"][0]["code"] == "archive_version_not_found"
            _no_store(denied)
        assert world.objects.attempts == attempts
        assert len(_success_downloads(seeded_app)) == 2


@pytest.fixture
def published_archive(seeded_app, tmp_path):
    project = _registry(seeded_app).create_project("Sealed project")
    factory = create_session_factory(seeded_app.state.persistence.engine)
    root = tmp_path / "archive"
    root.mkdir()
    objects = ArchiveObjects(root)
    moment = _now()
    experiment = "exp_" + "e" * 32
    result = "rreg_" + "a" * 32
    pool = "stgp_" + "b" * 32
    payloads = (
        b"v1-signal-window!!" + b"A" * CHUNK_BYTES,
        b"v2-signal-window!!" + b"B" * CHUNK_BYTES,
    )
    members = []
    for payload in payloads:
        source = tmp_path / f"{payload[:2].decode()}.bw"
        source.write_bytes(payload)
        with source.open("rb") as handle:
            members.append(objects.seal_fd(handle.fileno()))
    with factory() as session:
        session.add_all(
            [
                ExperimentRow(
                    experiment_id=experiment,
                    project_id=project.project_id,
                    stable_key="histone",
                    created_at=moment,
                ),
                StoragePoolRow(
                    storage_pool_id=pool,
                    config_key="sealed-pool",
                    display_name="Sealed pool",
                    created_at=moment,
                ),
                RegisteredResultRow(
                    result_id=result,
                    project_id=project.project_id,
                    stable_key="signal",
                    created_at=moment,
                ),
            ]
        )
        session.commit()
    with factory() as session:
        for number, member in enumerate(members, start=1):
            session.add_all(
                [
                    ExperimentRevisionRow(
                        experiment_revision_id="expr_" + str(number) * 32,
                        experiment_id=experiment,
                        project_id=project.project_id,
                        revision_number=number,
                        canonical_payload="{}",
                        payload_digest_scheme=EXPERIMENT_REVISION_PAYLOAD_DIGEST_SCHEME,
                        payload_digest=str(number) * 64,
                        created_at=moment,
                    ),
                    RegisteredResultRevisionRow(
                        result_revision_id="rrev_" + str(number) * 32,
                        result_id=result,
                        revision_number=number,
                        canonical_payload="{}",
                        digest_scheme=REVISION_DIGEST_SCHEME,
                        revision_digest=str(number) * 64,
                        created_at=moment,
                        storage_pool_id=pool,
                        relative_path=f"secret/v{number}.bw",
                        size_bytes=member.size_bytes,
                        content_sha256=member.sha256,
                    ),
                ]
            )
        session.commit()
    repository = ArchiveRepository(factory)
    published = [
        repository.publish(
            project_id=project.project_id,
            experiment_id=experiment,
            experiment_revision_id="expr_" + str(number) * 32,
            track_key="signal",
            display_name="signal.bw",
            assembly="hg38",
            track_type="bigwig",
            source={
                "kind": "registered",
                "result_id": result,
                "result_revision_id": "rrev_" + str(number) * 32,
            },
            members={"data": member},
        )
        for number, member in enumerate(members, start=1)
    ]
    collection = f"/api/v1/catalog/projects/{project.project_id}/experiments/{experiment}/archived-tracks"
    return collection, published, payloads


def test_published_repository_serves_the_sealed_copy(
    seeded_app, published_archive, tmp_path
) -> None:
    collection, published, payloads = published_archive
    result = published[0].source["result_id"]
    root = tmp_path / "archive"
    members = [version.members["data"] for version in published]
    secrets = (members[0].sha256, members[1].sha256, "secret/v1.bw", str(root))
    with ApiTestClient(seeded_app) as client:
        listed = client.get(collection)
        assert listed.status_code == 200, listed.text
        _no_store(listed)
        _redacted(listed, *secrets)
        body = listed.json()
        assert [item["version_number"] for item in body["items"]] == [2, 1]
        assert body["items"][0]["has_index"] is False
        assert body["items"][0]["assembly"] == "hg38"
        assert body["next_offset"] is None
        older = published[0].archive_version_id
        newer = published[1].archive_version_id
        assert older.startswith("aver_") and len(older) == 37
        detail = client.get(f"{collection}/{older}")
        assert detail.status_code == 200
        assert detail.json()["assembly"] == "hg38"
        assert detail.json()["source"] == {
            "kind": "registered",
            "result_id": result,
            "result_revision_id": "rrev_" + "1" * 32,
        }
        _redacted(detail, *secrets)
        exact = client.get(f"{collection}/{older}/content")
        assert exact.status_code == 200
        assert exact.content == payloads[0]
        published_downloads = _success_downloads(seeded_app)
        assert len(published_downloads) == 1
        _assert_download_target(
            published_downloads[0],
            published[0].project_id,
            result,
            "rrev_" + "1" * 32,
        )
        assert exact.headers["content-type"] == "application/octet-stream"
        _no_store(exact)
        window = client.get(
            f"{collection}/{older}/content",
            headers={"Range": "bytes=0-2"},
        )
        assert window.status_code == 206
        assert window.content == payloads[0][:3]
        assert window.headers["content-range"] == f"bytes 0-2/{len(payloads[0])}"
        current = client.get(f"{collection}/{newer}/content")
        assert current.content == payloads[1]
        index = client.get(f"{collection}/{older}/content.tbi")
        assert index.status_code == 404
        assert payloads[0] not in index.content
        replacement = tmp_path / "replaced"
        replacement.write_bytes(b"Z" * len(payloads[0]))
        replacement.replace(root / members[0].sha256)
        changed = client.get(f"{collection}/{older}/content")
        assert changed.status_code == 409
        assert changed.json()["issues"][0]["code"] == "archive_integrity"
        assert b"Z" not in changed.content
        assert payloads[0] not in changed.content
        _no_store(changed)
        untouched = client.get(f"{collection}/{newer}/content")
        assert untouched.status_code == 200
        assert untouched.content == payloads[1]


@pytest.mark.parametrize(
    "failure", [KeyError, RuntimeError], ids=["missing", "unavailable"]
)
def test_reader_account_can_be_lost_after_session_resolution(
    seeded_app, published_archive, monkeypatch, failure
):
    collection, versions, payloads = published_archive
    member, tokens = _member_session(seeded_app)
    seeded_app.state.test_auth_tokens = tokens
    detail = f"{collection}/{versions[0].archive_version_id}"
    content = f"{detail}/content"
    repository = seeded_app.state.authentication_repository
    authentication = seeded_app.state.authentication_service
    lookup = repository.get_account_by_id
    resolve = authentication.resolve_session
    diagnostic = "private account lookup diagnostic"

    def resolve_before_failure(token):
        # Allow the real session lookup to finish before the account becomes
        # unavailable to the archive's fresh authorization check.
        with monkeypatch.context() as session_lookup:
            session_lookup.setattr(repository, "get_account_by_id", lookup)
            principal = resolve(token)
        assert principal is not None and principal.user_id == member.user_id
        return principal

    def account_unavailable(user_id):
        assert user_id == member.user_id
        raise failure(diagnostic)

    with ApiTestClient(seeded_app) as client:
        with monkeypatch.context() as outage:
            outage.setattr(authentication, "resolve_session", resolve_before_failure)
            outage.setattr(repository, "get_account_by_id", account_unavailable)
            for url in (collection, detail, content):
                denied = client.get(url, headers={"Range": "bytes=0-7"})
                assert denied.status_code == 401
                assert denied.json()["issues"][0]["code"] == "AUTHENTICATION_REQUIRED"
                assert payloads[0][:8] not in denied.content
                _redacted(denied, diagnostic, member.user_id)
                _no_store(denied)
            assert _success_downloads(seeded_app) == ()

        retry = client.get(content, headers={"Range": "bytes=0-7"})
        assert retry.status_code == 206
        assert retry.content == payloads[0][:8]
        (download,) = _success_downloads(seeded_app)
        assert download.actor_user_id == member.user_id


@pytest.mark.parametrize(
    ("damaged", "error"),
    [
        pytest.param(False, "archive_offline", id="missing-copy"),
        pytest.param(True, "archive_integrity", id="corrupt-copy"),
    ],
)
def test_cli_restore_recovers_the_original_link_after_a_failed_attempt(
    seeded_app, published_archive, tmp_path, capsys, damaged, error
):
    collection, versions, payloads = published_archive
    original, newer = versions
    root = tmp_path / "archive"
    saved = tmp_path / "archive-backup.bw"
    member = original.members["data"]
    installed = root / member.sha256
    installed.rename(saved)
    if damaged:
        installed.write_bytes(b"X" * member.size_bytes)
        installed.chmod(0o440)
    command = [
        "archive",
        "restore",
        "--database-url",
        f"sqlite:///{tmp_path / 'platform.db'}",
        "--archive-root",
        str(root),
        "--project-id",
        original.project_id,
        "--experiment-id",
        original.experiment_id,
        "--archive-version-id",
        original.archive_version_id,
    ]
    url = f"{collection}/{original.archive_version_id}/content"
    repository = ArchiveRepository(
        create_session_factory(seeded_app.state.persistence.engine)
    )

    def current():
        return repository.get_version(
            original.project_id, original.experiment_id, original.archive_version_id
        )

    with ApiTestClient(seeded_app) as client:
        assert helixweave(command) == 1
        failed = capsys.readouterr()
        assert failed.out == ""
        assert json.loads(failed.err)["error"]["code"] == error
        assert str(root) not in failed.err
        assert current().members == original.members
        unavailable = client.get(url)
        assert unavailable.status_code == 409
        assert unavailable.json()["issues"][0]["code"] == error
        _no_store(unavailable)
        assert _success_downloads(seeded_app) == ()

        replacement = tmp_path / "restored.bw"
        replacement.write_bytes(saved.read_bytes())
        replacement.chmod(0o440)
        replacement.replace(installed)
        assert helixweave(command) == 0
        receipt = json.loads(capsys.readouterr().out)
        assert receipt["archive_version_id"] == original.archive_version_id
        assert receipt["version_number"] == original.version_number
        assert receipt["source"] == original.source
        assert receipt["members"]["data"]["sha256"] == member.sha256
        assert current().members != original.members
        restored = client.get(url, headers={"Range": "bytes=0-7"})
        assert restored.status_code == 206
        assert restored.content == payloads[0][:8]
        current_version = client.get(f"{collection}/{newer.archive_version_id}/content")
        assert current_version.status_code == 200
        assert current_version.content == payloads[1]

        assert helixweave(command) == 0
        assert json.loads(capsys.readouterr().out) == receipt


@pytest.mark.parametrize(
    ("table", "status", "code"),
    [
        pytest.param("experiments", 409, "archive_offline", id="catalog-scope"),
        pytest.param("registered_results", 409, "archive_offline", id="source-scope"),
        pytest.param(
            "archived_track_versions", 500, "INTERNAL_SERVER_ERROR", id="archive"
        ),
    ],
)
def test_archive_reads_recover_when_database_access_returns(
    seeded_app, published_archive, table, status, code
):
    from sqlalchemy import event

    collection, versions, payloads = published_archive
    detail = f"{collection}/{versions[0].archive_version_id}"
    content = f"{detail}/content"
    diagnostic = "private archive query diagnostic"
    engine = seeded_app.state.persistence.engine

    def deny_select(_connection, _cursor, statement, *_args):
        if statement.startswith("SELECT") and f"FROM {table} " in f"{statement} ":
            raise sqlite3.OperationalError(diagnostic)

    with ApiTestClient(seeded_app) as client:
        event.listen(engine, "before_cursor_execute", deny_select)
        try:
            for url in (collection, detail, content):
                failed = client.get(url)
                assert failed.status_code == status, failed.text
                assert failed.json()["issues"][0]["code"] == code
                _no_store(failed)
                _redacted(failed, diagnostic, payloads[0][:8].decode())
            assert _success_downloads(seeded_app) == ()
        finally:
            event.remove(engine, "before_cursor_execute", deny_select)
        assert client.get(collection).status_code == 200
        assert (
            client.get(detail).json()["archive_version_id"]
            == versions[0].archive_version_id
        )
        restored = client.get(content)
        assert restored.status_code == 200
        assert restored.content == payloads[0]
        (download,) = _success_downloads(seeded_app)
        _assert_download_target(
            download,
            versions[0].project_id,
            versions[0].source["result_id"],
            versions[0].source["result_revision_id"],
        )


@pytest.mark.parametrize(
    "coordinate",
    [
        "project_id",
        "experiment_id",
        "archive_version_id",
        "experiment_revision_id",
        "track_type",
        "source",
    ],
)
def test_archive_read_refuses_a_version_with_inconsistent_provenance(
    seeded_app, published_archive, monkeypatch, coordinate
):
    collection, versions, payloads = published_archive
    original, newer = versions
    wrong = {
        "project_id": "prj_" + "9" * 32,
        "experiment_id": _OTHER_EXPERIMENT,
        "archive_version_id": newer.archive_version_id,
        "experiment_revision_id": _OTHER_REVISION,
        "track_type": "longrange",
        "source": {"kind": "unknown"},
    }
    wrong_version = replace(original, **{coordinate: wrong[coordinate]})
    if coordinate == "archive_version_id":
        wrong_version = newer
    detail = f"{collection}/{original.archive_version_id}"

    def wrong_identity(_repository, project_id, experiment_id, archive_version_id):
        assert (project_id, experiment_id, archive_version_id) == (
            original.project_id,
            original.experiment_id,
            original.archive_version_id,
        )
        return wrong_version

    monkeypatch.setattr(ArchiveRepository, "get_version", wrong_identity)
    with ApiTestClient(seeded_app) as client:
        for url in (detail, f"{detail}/content"):
            denied = client.get(url)
            assert denied.status_code == 404
            assert denied.json()["issues"][0]["code"] == "archive_version_not_found"
            assert all(payload[:8] not in denied.content for payload in payloads)
            _no_store(denied)
        assert _success_downloads(seeded_app) == ()


def test_archive_read_refuses_a_version_with_missing_sealed_member(
    seeded_app, published_archive, monkeypatch
):
    collection, versions, payloads = published_archive
    original = versions[0]
    missing_data = replace(original, members={})
    monkeypatch.setattr(ArchiveRepository, "get_version", lambda *_: missing_data)

    with ApiTestClient(seeded_app) as client:
        response = client.get(f"{collection}/{original.archive_version_id}/content")
        assert response.status_code == 400
        assert response.json()["issues"][0]["code"] == "archive_invalid"
        assert payloads[0][:8] not in response.content
        _no_store(response)
        assert _success_downloads(seeded_app) == ()


def test_unconfigured_volume_preserves_history(
    seeded_app, published_archive, tmp_path, monkeypatch
):
    collection, versions, payloads = published_archive
    monkeypatch.delenv(ARCHIVE_ROOT_ENV)
    unconfigured = create_app(
        database_url=f"sqlite:///{tmp_path / 'platform.db'}",
        workspace_root=tmp_path / "workspaces",
    )
    try:
        unconfigured.state.test_auth_tokens = seeded_app.state.test_auth_tokens
        with ApiTestClient(unconfigured) as client:
            assert client.get(collection).status_code == 200
            offline = client.get(
                f"{collection}/{versions[1].archive_version_id}/content"
            )
            assert offline.status_code == 409
            assert offline.json()["issues"][0]["code"] == "archive_offline"
            assert payloads[1] not in offline.content
            _no_store(offline)
    finally:
        unconfigured.state.run_queue.close()
        unconfigured.state.persistence.close()


def test_registered_get_verifies_the_whole_window_before_auditing(
    seeded_app, published_archive, monkeypatch
) -> None:
    collection, versions, payloads = published_archive
    url = f"{collection}/{versions[0].archive_version_id}/content"
    read = ArchiveReader.read

    def unreadable_second_chunk(reader, start, end):
        if end > CHUNK_BYTES:
            raise ArchiveStoreError("archive_integrity")
        return read(reader, start, end)

    monkeypatch.setattr(ArchiveReader, "read", unreadable_second_chunk)
    with ApiTestClient(seeded_app) as client:
        for headers in ({}, {"Range": f"bytes={CHUNK_BYTES - 2}-{CHUNK_BYTES + 3}"}):
            response = client.get(url, headers=headers)
            assert response.status_code == 409
            assert response.json()["issues"][0]["code"] == "archive_integrity"
            assert b"v1-signal-window" not in response.content
            _no_store(response)
        assert _success_downloads(seeded_app) == ()
        readable = client.get(url, headers={"Range": "bytes=0-5"})
        assert readable.status_code == 206
        assert readable.content == payloads[0][:6]
        assert len(_success_downloads(seeded_app)) == 1
