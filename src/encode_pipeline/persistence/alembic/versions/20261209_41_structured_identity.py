"""Store structured workflow build coordinates alongside historical identities."""

from alembic import op
import sqlalchemy as sa

revision = "20261209_41"
down_revision = "20261126_40"
branch_labels = None
depends_on = None


def upgrade():
    # Native SQLite column operations retain incoming FKs, triggers and indexes.
    op.execute("UPDATE alembic_version SET version_num = version_num")
    for table, column in (
        ("validated_input_snapshots", "build_digest"),
        ("run_workflow_build_identities", "digest"),
    ):
        op.add_column(table, sa.Column("nullable_digest", sa.String(64), nullable=True))
        op.execute(f"UPDATE {table} SET nullable_digest = {column}")
        op.execute(f"ALTER TABLE {table} DROP COLUMN {column}")
        op.execute(f"ALTER TABLE {table} RENAME COLUMN nullable_digest TO {column}")
        scheme = "build_scheme" if column == "build_digest" else "scheme"
        op.execute(
            f"ALTER TABLE {table} ADD COLUMN identity_fields JSON "
            f"CONSTRAINT ck_{table}_identity_scheme CHECK (({scheme} = 'helixweave-identity-v1' AND {column} IS NULL AND identity_fields IS NOT NULL) "
            f"OR ({scheme} <> 'helixweave-identity-v1' AND identity_fields IS NULL AND {column} IS NOT NULL "
            f"AND length({column}) = 64 AND {column} NOT GLOB '*[^0-9a-f]*'))"
        )


def downgrade():
    tables = (
        ("validated_input_snapshots", "build_digest"),
        ("run_workflow_build_identities", "digest"),
    )
    for table, column in tables:
        if op.get_bind().scalar(
            sa.text(
                f"SELECT 1 FROM {table} WHERE identity_fields IS NOT NULL OR {column} IS NULL LIMIT 1"
            )
        ):
            raise RuntimeError("Restore the verified pre-upgrade database backup.")
    op.execute("UPDATE alembic_version SET version_num = version_num")
    for table, column in tables:
        op.add_column(
            table,
            sa.Column(
                "legacy_digest", sa.String(64), nullable=False, server_default=""
            ),
        )
        op.execute(f"ALTER TABLE {table} DROP COLUMN identity_fields")
        op.execute(f"UPDATE {table} SET legacy_digest = {column}")
        op.execute(f"ALTER TABLE {table} DROP COLUMN {column}")
        op.execute(f"ALTER TABLE {table} RENAME COLUMN legacy_digest TO {column}")
