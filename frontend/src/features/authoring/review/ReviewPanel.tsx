import { ShieldCheck } from 'lucide-react';
import type { ValidationResponseV1 } from '../../../api/generated/models';
import type { SampleColumn } from '../../../contracts/schemaContract';
import type { SampleTransportRow } from '../../../contracts/types';
import { StatusPill } from '../../../components/scientific/StatusPill';
import { Button } from '../../../components/ui/button';
import { DigestCopy } from '../../../components/scientific/DigestCopy';

export function ReviewPanel({
  samples,
  columns,
  summary,
  validation,
  pending,
  frozen,
  onValidate,
  onCreate,
  creating,
  onEdit,
}: {
  samples: SampleTransportRow[];
  columns: SampleColumn[];
  summary: string;
  validation: ValidationResponseV1 | null;
  pending: boolean;
  frozen: boolean;
  onValidate: (mode: 'shadow' | 'issue_snapshot') => void;
  onCreate: () => void;
  creating: boolean;
  onEdit: () => void;
}) {
  const preview = samples.slice(0, 100);
  const snapshot = validation?.valid && validation.snapshot_id && validation.snapshot_sha256;
  const locked = pending || frozen || creating;

  return (
    <section className="space-y-4">
      <div className="flex flex-wrap items-center justify-between gap-3">
        <div className="min-w-0">
          <h2 className="m-0 text-xl font-medium tracking-tight tnum">{summary}</h2>
          <p className="mb-0 mt-1 text-sm text-ink-muted">
            {samples.length ? 'Check the submitted values in draft order.' : 'Complete the inputs to preview the submitted values.'}
            {preview.length < samples.length && ' Showing the first 100 records. Validation checks all records.'}
          </p>
        </div>
        <Button size="sm" onClick={onEdit}>Edit inputs</Button>
      </div>
      {preview.length > 0 && (
        <div className="max-h-[38dvh] overflow-auto rounded-xl border border-border-hairline" role="region" aria-label="Submission preview" tabIndex={0}>
          <table className="data-table min-w-max">
            <thead className="sticky top-0 z-10">
              <tr>
                <th scope="col">#</th>
                {columns.map((column) => <th key={column.key} scope="col" title={column.key}>{column.label}</th>)}
              </tr>
            </thead>
            <tbody>
              {preview.map((row, index) => (
                <tr key={index}>
                  <td className="tnum text-ink-muted">{index + 1}</td>
                  {columns.map(({ key, kind }) => (
                    <td key={key} className={kind === 'string' ? 'font-mono' : 'tnum'}>
                      {row[key] === '' ? <span title="Empty string" className="text-ink-muted">&lt;""&gt;</span> : row[key] ?? <span title="Omitted">—</span>}
                    </td>
                  ))}
                </tr>
              ))}
            </tbody>
          </table>
        </div>
      )}
      <div className="flex flex-wrap items-center justify-between gap-3">
        <p className="m-0 max-w-lg text-sm text-ink-muted">
          Shadow Validate checks the draft. Issue Snapshot validates and saves the exact inputs for a new run. Editing the draft clears the snapshot.
        </p>
        <div className="flex flex-wrap items-center gap-2">
          <Button disabled={locked} onClick={() => onValidate('shadow')}>Shadow Validate</Button>
          <Button variant={snapshot ? 'secondary' : 'primary'} disabled={locked} onClick={() => onValidate('issue_snapshot')}>
            <ShieldCheck aria-hidden="true" size={15} /> Issue Snapshot
          </Button>
        </div>
      </div>
      <div className="flex flex-wrap items-center justify-between gap-3 border-t border-border-hairline pt-4">
        <div role="status" className="flex min-w-0 flex-wrap items-center gap-2 text-sm text-ink-muted">
          {pending ? 'Validating…' : validation && (
            <StatusPill
              status={validation.valid ? 'SUCCEEDED' : 'FAILED'}
              label={validation.valid ? 'Scientific Validation Passed' : 'Validation Blocked'}
            />
          )}
          {snapshot && (
            <>
              <span className="break-all">Snapshot {validation.snapshot_id}</span>
              <DigestCopy value={snapshot} label="Snapshot SHA-256" showLabel />
            </>
          )}
        </div>
        <Button variant={snapshot ? 'primary' : 'secondary'} disabled={locked || !snapshot} onClick={onCreate}>
          {creating ? 'Creating…' : 'Create Run (does not start)'}
        </Button>
      </div>
    </section>
  );
}
