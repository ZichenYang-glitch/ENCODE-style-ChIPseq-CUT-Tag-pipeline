"""Maintain sample revision projections used by the scientific comparison stack."""

from __future__ import annotations

import json

from sqlalchemy import select
from sqlalchemy.orm import Session

from encode_pipeline.persistence.models import (
    CatalogTermRevisionRow,
    CatalogTermRow,
    SampleCatalogProjectionRow,
    SampleCatalogValueRow,
    SampleRevisionCatalogTrustRow,
    SampleRevisionHeadRow,
    SampleRevisionRow,
)
from encode_pipeline.platform.data_registry import SampleRevision
from encode_pipeline.platform.experiment_catalog import (
    SampleCatalogBlock,
    TermLookup,
    TermPin,
    catalog_payload_invalid,
    interpret_sample_catalog,
    projection_rows_from_block,
)


class SessionTermLookup(TermLookup):
    """Resolve term revisions inside the caller's transaction."""

    def __init__(self, session: Session) -> None:
        self._session = session
        self._cache: dict[str, TermPin | None] = {}

    def __call__(self, term_revision_id: str) -> TermPin | None:
        if term_revision_id in self._cache:
            return self._cache[term_revision_id]
        row = self._session.get(CatalogTermRevisionRow, term_revision_id)
        if row is None:
            self._cache[term_revision_id] = None
            return None
        term = self._session.get(CatalogTermRow, row.term_id)
        if term is None:
            self._cache[term_revision_id] = None
            return None
        pin = TermPin(
            term_id=term.term_id,
            term_revision_id=row.term_revision_id,
            term_type=term.term_type,
            display_name=row.display_name,
            archived=term.archived_at is not None,
        )
        self._cache[term_revision_id] = pin
        return pin


def sync_sample_revision_state(
    session: Session,
    revision: SampleRevision,
    *,
    allow_catalog: bool,
    catalog_trusted: bool | None = None,
) -> None:
    """Point the sample head at this revision and refresh its projection."""

    attributes = json.loads(revision.canonical_payload)["attributes"]
    if not isinstance(attributes, dict):
        raise catalog_payload_invalid()
    if "catalog" in attributes and not allow_catalog:
        from encode_pipeline.platform.experiment_catalog import (
            CatalogBlockRequiresCatalogCommand,
        )

        raise CatalogBlockRequiresCatalogCommand()
    head = session.get(SampleRevisionHeadRow, revision.sample_id)
    if head is None:
        session.add(
            SampleRevisionHeadRow(
                sample_id=revision.sample_id,
                project_id=revision.project_id,
                sample_revision_id=revision.sample_revision_id,
                revision_number=revision.revision_number,
            )
        )
    else:
        head.sample_revision_id = revision.sample_revision_id
        head.revision_number = revision.revision_number
        head.project_id = revision.project_id
    if catalog_trusted is None:
        catalog_trusted = _previous_catalog_trusted(session, revision)
    _record_catalog_trust(session, revision.sample_revision_id, catalog_trusted)
    replace_sample_projection(
        session,
        revision,
        catalog_trusted=catalog_trusted,
    )
    session.flush()


def replace_sample_projection(
    session: Session,
    revision: SampleRevision,
    *,
    catalog_trusted: bool,
) -> None:
    """Project a sample revision without promoting an untrusted catalog key."""

    payload = revision.canonical_payload
    attributes = json.loads(payload)["attributes"]
    block = None
    if catalog_trusted and isinstance(attributes, dict) and "catalog" in attributes:
        block = interpret_sample_catalog(
            attributes["catalog"],
            SessionTermLookup(session),
            for_write=False,
        )
    _write_sample_projection(
        session,
        revision,
        block,
        catalog_trusted=catalog_trusted,
    )
    if session.get(SampleRevisionRow, revision.sample_revision_id) is not None:
        stored = session.get(SampleRevisionRow, revision.sample_revision_id)
        if stored is not None and stored.canonical_payload != payload:
            raise catalog_payload_invalid()


def _previous_catalog_trusted(session: Session, revision: SampleRevision) -> bool:
    """A copied block stays classified only when the previous write was trusted."""

    if revision.revision_number <= 1:
        return False
    previous_id = session.scalar(
        select(SampleRevisionRow.sample_revision_id).where(
            SampleRevisionRow.sample_id == revision.sample_id,
            SampleRevisionRow.revision_number == revision.revision_number - 1,
        )
    )
    if previous_id is None:
        return False
    return _catalog_trust(session, previous_id)


def _catalog_trust(session: Session, sample_revision_id: str) -> bool:
    """Read the trust bit stored on the revision, not on its projection."""

    row = session.get(SampleRevisionCatalogTrustRow, sample_revision_id)
    return row is not None and bool(row.catalog_trusted)


def _record_catalog_trust(
    session: Session,
    sample_revision_id: str,
    trusted: bool,
) -> None:
    """Keep the classification source after the projection tables are removed."""

    session.add(
        SampleRevisionCatalogTrustRow(
            sample_revision_id=sample_revision_id,
            catalog_trusted=1 if trusted else 0,
        )
    )


def _write_sample_projection(
    session: Session,
    revision: SampleRevision,
    block: SampleCatalogBlock | None,
    *,
    catalog_trusted: bool,
) -> None:
    session.query(SampleCatalogValueRow).filter(
        SampleCatalogValueRow.sample_revision_id == revision.sample_revision_id
    ).delete(synchronize_session=False)
    session.query(SampleCatalogProjectionRow).filter(
        SampleCatalogProjectionRow.sample_revision_id == revision.sample_revision_id
    ).delete(synchronize_session=False)
    session.flush()
    scalar, values = projection_rows_from_block(block)
    session.add(
        SampleCatalogProjectionRow(
            sample_revision_id=revision.sample_revision_id,
            project_id=revision.project_id,
            sample_id=revision.sample_id,
            catalog_state=scalar["catalog_state"],
            catalog_trusted=1 if catalog_trusted else 0,
            species_status=scalar.get("species_status"),
            species_term_id=scalar.get("species_term_id"),
            species_term_revision_id=scalar.get("species_term_revision_id"),
            tissue_status=scalar.get("tissue_status"),
            tissue_term_id=scalar.get("tissue_term_id"),
            tissue_term_revision_id=scalar.get("tissue_term_revision_id"),
            cell_type_status=scalar.get("cell_type_status"),
            cell_line_status=scalar.get("cell_line_status"),
            treatment_status=scalar.get("treatment_status"),
            tag_status=scalar.get("tag_status"),
        )
    )
    for value in values:
        session.add(
            SampleCatalogValueRow(
                sample_revision_id=revision.sample_revision_id,
                field_name=value["field_name"],
                term_id=value["term_id"],
                term_revision_id=value["term_revision_id"],
            )
        )
    session.flush()
