import { createColumnHelper, flexRender, getCoreRowModel, useReactTable } from '@tanstack/react-table';
import { ShieldCheck, Sparkles } from 'lucide-react';
import { useMemo } from 'react';
import type { Issue, ValidationResponseV1 } from '../../../api/generated/models';
import type { SampleTransportRow } from '../../../contracts/types';
import { IssueLink } from '../../../components/scientific/IssueLink';
import { StatusPill } from '../../../components/scientific/StatusPill';
import { Button } from '../../../components/ui/button';
import { DigestCopy } from '../../../components/scientific/DigestCopy';

const reviewColumnHelper = createColumnHelper<SampleTransportRow>();

export function ReviewPanel({
  samples,
  issues,
  validation,
  pending,
  frozen = false,
  onValidate,
  onCreate,
  creating,
  onFocusIssue,
}: {
  samples: SampleTransportRow[];
  issues: Issue[];
  validation: ValidationResponseV1 | null;
  pending: boolean;
  frozen?: boolean;
  onValidate: (mode: 'shadow' | 'issue_snapshot') => void;
  onCreate: () => void;
  creating: boolean;
  onFocusIssue: (path: string) => void;
}) {
  const columns = useMemo(
    () =>
      Object.keys(samples[0] ?? {}).map((key) =>
        reviewColumnHelper.accessor((row) => row[key], {
          id: key,
          header: key,
          cell: (info) => <span className="metric">{String(info.getValue() ?? '—')}</span>,
        }),
      ),
    [samples],
  );
  const data = useMemo(() => samples.slice(0, 100), [samples]);
  const table = useReactTable({ data, columns, getCoreRowModel: getCoreRowModel() });
  const errorCount = issues.filter((item) => item.severity === 'error').length;
  const warningCount = issues.filter((item) => item.severity !== 'error').length;

  return (
    <div className="space-y-3">
      <section className="panel overflow-hidden">
        <div className="panel-header">
          <div>
            <h2 className="panel-title">Review · normalized transport copy</h2>
            <p className="m-0 text-xs text-ink-muted">
              Editing strings remain untouched. Explicit <code className="metric-chip">validateWorkflow.mode</code> is required on every check.
            </p>
          </div>
          <div className="flex flex-wrap items-center gap-2">
            <Button disabled={pending || frozen} onClick={() => onValidate('shadow')}>
              Shadow Validate
            </Button>
            <Button variant="primary" disabled={pending || frozen} onClick={() => onValidate('issue_snapshot')}>
              <ShieldCheck aria-hidden="true" size={14} />
              {pending ? 'Validating…' : 'Issue Snapshot'}
            </Button>
          </div>
        </div>
        <div className="grid gap-2 border-b border-border-hairline bg-surface-inset/30 p-3 text-xs sm:grid-cols-2">
          <div className="rounded-md border border-border-hairline bg-surface p-2.5">
            <div className="flex items-center justify-between gap-2">
              <strong className="font-semibold text-ink">Shadow Validate</strong>
              <code className="metric-chip">mode="shadow"</code>
            </div>
            <p className="mb-0 mt-1 text-ink-muted">Read-only dry run against Pack validate hook. Never issues a snapshot or mutates draft state.</p>
          </div>
          <div className="rounded-md border border-accent/40 bg-surface-selected/45 p-2.5">
            <div className="flex items-center justify-between gap-2">
              <strong className="font-semibold text-ink">Issue Snapshot</strong>
              <code className="metric-chip">mode="issue_snapshot"</code>
            </div>
            <p className="mb-0 mt-1 text-ink-muted">Seals an immutable <span className="font-mono">snapshot_id + SHA-256</span> required to unlock Create Run below.</p>
          </div>
        </div>
        {validation && (
          <div className={`m-3 flex flex-wrap items-center gap-3 rounded-md border px-3 py-2 text-xs ${validation.valid ? 'notice-success' : 'notice-error'}`}>
            <StatusPill
              status={validation.valid ? 'SUCCEEDED' : 'FAILED'}
              label={validation.valid ? 'Scientific Validation Passed' : 'Validation Blocked'}
            />
            <span>
              snapshot_id: <code className="metric-chip">{validation.snapshot_id ?? 'null (shadow)'}</code>
            </span>
            {validation.snapshot_sha256 && <DigestCopy value={validation.snapshot_sha256} label="Snapshot SHA-256" showLabel />}
          </div>
        )}
      </section>

      <section className="panel overflow-hidden">
        <div className="panel-header">
          <h2 className="panel-title">Validation Tray · {issues.length} issue(s)</h2>
          {issues.length > 0 && (
            <div className="flex items-center gap-2 text-xs">
              {errorCount > 0 && <StatusPill status="FAILED" label={`${errorCount} error(s)`} />}
              {warningCount > 0 && <StatusPill status="FILTERED" label={`${warningCount} warning(s)`} />}
            </div>
          )}
        </div>
        <div className="p-3">
          {issues.length > 0 ? (
            <ul className="m-0 list-none divide-y divide-border-hairline p-0">
              {issues.map((issue, index) => (
                <IssueLink key={`${issue.code}-${issue.path}-${index}`} issue={issue} onFocus={onFocusIssue} />
              ))}
            </ul>
          ) : (
            <p className="m-0 text-sm text-ink-muted">No issues returned. A shadow result never creates a snapshot or changes the draft.</p>
          )}
        </div>
      </section>

      <section className="panel overflow-hidden">
        <div className="panel-header">
          <h2 className="panel-title">Normalized Sample Preview · {data.length}/{samples.length} row(s)</h2>
          <span className="text-xs text-ink-muted">Showing up to 100 rows; validation always submits the full bounded draft.</span>
        </div>
        <div className="max-h-72 overflow-auto">
          <table className="data-table min-w-max">
            <thead className="sticky top-0 z-10">
              {table.getHeaderGroups().map((group) => (
                <tr key={group.id}>
                  {group.headers.map((header) => (
                    <th key={header.id}>{flexRender(header.column.columnDef.header, header.getContext())}</th>
                  ))}
                </tr>
              ))}
            </thead>
            <tbody>
              {table.getRowModel().rows.map((row) => (
                <tr key={row.id}>
                  {row.getVisibleCells().map((cell) => (
                    <td key={cell.id}>{flexRender(cell.column.columnDef.cell, cell.getContext())}</td>
                  ))}
                </tr>
              ))}
            </tbody>
          </table>
          {samples.length === 0 && (
            <div className="empty-state m-3">
              <p className="m-0 text-sm font-medium text-ink">No normalized sample rows ready.</p>
              <p className="m-0 text-xs">Return to Samples to enter or import at least one valid sample row.</p>
            </div>
          )}
        </div>
      </section>

      <div className="panel-elevated sticky bottom-2 flex flex-wrap items-center justify-between gap-2 px-3.5 py-3">
        <p className="m-0 flex items-center gap-2 text-xs text-ink-muted">
          <Sparkles aria-hidden="true" size={14} className="shrink-0 text-accent" />
          <span>Create consumes only a fresh server-issued snapshot. Any draft edit immediately stales it.</span>
        </p>
        <Button
          variant="primary"
          disabled={frozen || !validation?.valid || !validation.snapshot_id || !validation.snapshot_sha256 || creating}
          onClick={onCreate}
        >
          {creating ? 'Creating…' : 'Create Run (does not start)'}
        </Button>
      </div>
    </div>
  );
}
