import { useState } from 'react';
import { ShieldCheck } from 'lucide-react';
import { Link } from 'react-router-dom';
import type { ValidationResponseV1 } from '../../../api/generated/models';
import type { SampleColumn } from '../../../contracts/schemaContract';
import type { DraftSampleRow, SampleTransportRow } from '../../../contracts/types';
import { StatusPill } from '../../../components/scientific/StatusPill';
import { Button } from '../../../components/ui/button';
import { DigestCopy } from '../../../components/scientific/DigestCopy';

const pageSize = 100;

export function ReviewPanel({
  samples,
  rows,
  columns,
  summary,
  validation,
  pending,
  blockedReason,
  pendingStep,
  onSubmit,
  creating,
  onEdit,
}: {
  samples: SampleTransportRow[];
  rows: DraftSampleRow[];
  columns: SampleColumn[];
  summary: string;
  validation: ValidationResponseV1 | null;
  pending: boolean;
  blockedReason: string | null;
  pendingStep?: 'confirm' | 'retry';
  onSubmit: (action: 'preview' | 'prepare') => void;
  creating: boolean;
  onEdit: () => void;
}) {
  const [requestedPage, setPage] = useState(0);
  const page = Math.min(requestedPage, Math.max(0, Math.ceil(samples.length / pageSize) - 1));
  const start = page * pageSize;
  const preview = samples.slice(start, start + pageSize);
  const showNames = rows.some(row => row.annotations?.display_name);
  const snapshot = validation?.valid && validation.snapshot_id && validation.snapshot_sha256;
  const locked = pending || Boolean(blockedReason) || creating;
  let guidance = 'Check and save inputs, then create one run. Start it separately once the site is ready.';
  if (creating) guidance = 'Saving the run. Computation has not started.';
  else if (pending) guidance = 'Checking all records. Computation has not started.';
  else if (blockedReason) guidance = blockedReason;
  else if (pendingStep === 'retry') guidance = 'The run may already exist. Retrying here sends the same request.';
  else if (pendingStep === 'confirm') guidance = 'Review the issues above. Continue with these inputs or edit them first.';
  else if (validation?.valid === false) guidance = 'Correct the inputs, then check again.';

  return (
    <section className="space-y-4">
      <div className="flex flex-wrap items-center justify-between gap-3">
        <div className="min-w-0">
          <h2 className="m-0 text-xl font-medium tracking-tight tnum">{summary}</h2>
          <p className="mb-0 mt-1 text-sm text-ink-muted">
            {samples.length ? 'Review values in draft order. Check again after edits.' : 'Complete the inputs to preview the submitted values.'}
            {samples.length > pageSize && ' Validation checks all records.'}
          </p>
        </div>
        {samples.length > pageSize && (
          <div className="flex flex-wrap items-center gap-2">
            <Button size="sm" disabled={!page} onClick={() => setPage(page - 1)}>Previous page</Button>
            <span className="text-xs tnum" aria-live="polite">{start + 1}–{start + preview.length} of {samples.length}</span>
            <Button size="sm" disabled={start + preview.length >= samples.length} onClick={() => setPage(page + 1)}>Next page</Button>
          </div>
        )}
        <Button size="sm" disabled={creating} onClick={onEdit}>Edit inputs</Button>
      </div>
      {preview.length > 0 && (
        <div key={page} className="max-h-[38dvh] overflow-auto rounded-xl border border-border-hairline" role="region" aria-label="Submission preview" tabIndex={0}>
          <table className="data-table min-w-max">
            <thead className="sticky top-0 z-10">
              <tr>
                <th scope="col">#</th>
                {showNames && <th scope="col">Display name</th>}
                {columns.map((column) => <th key={column.key} scope="col" title={column.key}>{column.label}</th>)}
              </tr>
            </thead>
            <tbody>
              {preview.map((row, index) => (
                <tr key={index}>
                  <td className="tnum text-ink-muted">{start + index + 1}</td>
                  {showNames && <td className="max-w-64 whitespace-pre-wrap [overflow-wrap:anywhere]">{rows[start + index].annotations?.display_name}</td>}
                  {columns.map(({ key, kind }) => (
                    <td key={key} className={kind === 'string' ? 'whitespace-pre-wrap font-mono' : 'tnum'}>
                      {row[key] === '' ? <span title="Empty string" className="text-ink-muted">&lt;""&gt;</span> : row[key] ?? <span title="Omitted">—</span>}
                    </td>
                  ))}
                </tr>
              ))}
            </tbody>
          </table>
        </div>
      )}
      <div className="sticky bottom-0 z-10 space-y-2 border-t border-border-hairline bg-surface py-3">
        <div className="flex flex-wrap items-center justify-between gap-3">
          <div role="status" className="flex-[1_1_22rem] space-y-1 text-sm text-ink-muted">
            {validation && (
              <StatusPill status={validation.valid ? 'SUCCEEDED' : 'FAILED'}
                label={snapshot ? 'Inputs checked' : validation.valid ? 'Check passed · No copy saved' : 'Input check failed'} />
            )}
            <p id="review-guidance">{guidance}</p>
          </div>
          {/* A fast warning response must not turn the second click into confirmation. */}
          <Button variant="primary" className="max-sm:w-full" aria-describedby="review-guidance" disabled={locked}
            onClick={event => { if (event.detail < 2) onSubmit('prepare'); }}>
            <ShieldCheck aria-hidden="true" size={15} />
            {creating ? 'Preparing…' : pending ? 'Checking…' : pendingStep === 'retry' ? 'Retry preparation'
              : pendingStep === 'confirm' ? 'Continue preparation' : 'Prepare run'}
          </Button>
        </div>
        {snapshot ? (
          <details key="saved" className="text-xs text-ink-muted">
            <summary>Checked input details</summary>
            <div className="mt-2 flex flex-wrap items-center gap-3">
              <span className="break-all">Snapshot {validation.snapshot_id}</span>
              <DigestCopy value={snapshot} label="Snapshot SHA-256" showLabel />
            </div>
          </details>
        ) : (
          <details key="draft" className="text-xs text-ink-muted">
            <summary>Check without saving a copy</summary>
            <div className="mt-2 flex flex-wrap items-center gap-3">
              <span>This preview checks all records without saving a snapshot or creating a run.</span>
              <Button size="sm" disabled={locked} onClick={() => onSubmit('preview')}>Check only</Button>
            </div>
          </details>
        )}
        <p className="text-xs text-ink-muted">
          Interrupted or reloaded? <Link className="font-medium text-accent underline underline-offset-2" to="/runs">Check Runs</Link> first.
        </p>
      </div>
    </section>
  );
}
