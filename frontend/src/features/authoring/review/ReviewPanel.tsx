import { createColumnHelper, flexRender, getCoreRowModel, useReactTable } from '@tanstack/react-table';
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
  const columns = useMemo(() => Object.keys(samples[0] ?? {}).map((key) => reviewColumnHelper.accessor((row) => row[key], { id: key, header: key, cell: (info) => <span className="metric">{String(info.getValue() ?? '—')}</span> })), [samples]);
  const data = useMemo(() => samples.slice(0, 100), [samples]);
  const table = useReactTable({ data, columns, getCoreRowModel: getCoreRowModel() });
  return (
    <div className="space-y-3">
      <section className="panel p-3">
        <div className="flex flex-wrap items-center justify-between gap-2"><div><h2 className="panel-title">Review · normalized transport copy</h2><p className="m-0 text-xs text-ink-muted">Editing strings are unchanged. Showing at most 100 rows; validation always sends the full bounded draft.</p></div><div className="flex flex-wrap gap-2"><Button disabled={pending || frozen} onClick={() => onValidate('shadow')}>Shadow Validate</Button><Button variant="primary" disabled={pending || frozen} onClick={() => onValidate('issue_snapshot')}>{pending ? 'Validating…' : 'Issue Snapshot'}</Button></div></div>
        {validation && <div className="notice mt-3 flex flex-wrap items-center gap-3"><StatusPill status={validation.valid ? 'SUCCEEDED' : 'FAILED'} label={validation.valid ? 'Scientific Validation Passed' : 'Validation Blocked'} /><span className="text-xs">snapshot_id: <code className="metric">{validation.snapshot_id ?? 'null (shadow)'}</code></span>{validation.snapshot_sha256 && <DigestCopy value={validation.snapshot_sha256} label="Snapshot SHA-256" />}</div>}
      </section>
      <section className="panel overflow-auto"><table className="data-table min-w-max"><thead>{table.getHeaderGroups().map((group) => <tr key={group.id}>{group.headers.map((header) => <th key={header.id}>{flexRender(header.column.columnDef.header, header.getContext())}</th>)}</tr>)}</thead><tbody>{table.getRowModel().rows.map((row) => <tr key={row.id}>{row.getVisibleCells().map((cell) => <td key={cell.id}>{flexRender(cell.column.columnDef.cell, cell.getContext())}</td>)}</tr>)}</tbody></table></section>
      <section className="panel p-3"><h2 className="panel-title">Validation Tray · {issues.length} issue(s)</h2>{issues.length > 0 ? <ul className="m-0 list-none divide-y divide-border-hairline p-0">{issues.map((issue, index) => <IssueLink key={`${issue.code}-${issue.path}-${index}`} issue={issue} onFocus={onFocusIssue} />)}</ul> : <p className="text-sm text-ink-muted">No issues returned. A shadow result never creates a snapshot or changes the draft.</p>}</section>
      <div className="sticky bottom-0 flex flex-wrap items-center justify-between gap-2 rounded-md border border-border-strong bg-surface p-3"><p className="m-0 text-xs text-ink-muted">Create consumes only a fresh server-issued snapshot. Draft edits immediately stale it.</p><Button variant="primary" disabled={frozen || !validation?.valid || !validation.snapshot_id || !validation.snapshot_sha256 || creating} onClick={onCreate}>{creating ? 'Creating…' : 'Create Run (does not start)'}</Button></div>
    </div>
  );
}
