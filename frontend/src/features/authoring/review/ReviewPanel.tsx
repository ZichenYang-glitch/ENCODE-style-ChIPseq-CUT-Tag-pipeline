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
  blockedReason,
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
  blockedReason: string | null;
  onValidate: (mode: 'shadow' | 'issue_snapshot') => void;
  onCreate: () => void;
  creating: boolean;
  onEdit: () => void;
}) {
  const preview = samples.slice(0, 100);
  const snapshot = validation?.valid && validation.snapshot_id && validation.snapshot_sha256;
  const locked = pending || Boolean(blockedReason) || creating;
  let guidance = 'Check all records and save a copy of the inputs. No run will start.';
  if (creating) guidance = 'Preparing the run. You’ll confirm before computation starts.';
  else if (pending) guidance = 'Checking all records. No run will start.';
  else if (blockedReason) guidance = blockedReason;
  else if (snapshot) guidance = 'Save the run and check that the site is ready. You’ll start it separately.';
  else if (validation?.valid === false) guidance = 'Correct the inputs, then check again.';

  return (
    <section className="space-y-4">
      <div className="flex flex-wrap items-center justify-between gap-3">
        <div className="min-w-0">
          <h2 className="m-0 text-xl font-medium tracking-tight tnum">{summary}</h2>
          <p className="mb-0 mt-1 text-sm text-ink-muted">
            {samples.length ? 'Review values in draft order. Check again after edits.' : 'Complete the inputs to preview the submitted values.'}
            {preview.length < samples.length && ' Showing the first 100 records. Validation checks all records.'}
          </p>
        </div>
        <Button size="sm" disabled={creating} onClick={onEdit}>Edit inputs</Button>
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
      <div className="sticky bottom-0 z-10 space-y-2 border-t border-border-hairline bg-surface py-3">
        <div className="flex flex-wrap items-center justify-between gap-3">
          <div role="status" className="flex-[1_1_22rem] space-y-1 text-sm text-ink-muted">
            {validation && (
              <StatusPill status={validation.valid ? 'SUCCEEDED' : 'FAILED'}
                label={snapshot ? 'Inputs checked' : validation.valid ? 'Check passed · No copy saved' : 'Input check failed'} />
            )}
            <p id="review-guidance">{guidance}</p>
          </div>
          {snapshot ? (
            <Button variant="primary" className="max-sm:w-full" aria-describedby="review-guidance" disabled={locked} onClick={onCreate}>
              {creating ? 'Preparing…' : 'Prepare run'}
            </Button>
          ) : (
            <Button variant="primary" className="max-sm:w-full" aria-describedby="review-guidance" disabled={locked} onClick={() => onValidate('issue_snapshot')}>
              <ShieldCheck aria-hidden="true" size={15} /> {pending ? 'Checking…' : 'Check inputs'}
            </Button>
          )}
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
              <span>This preview won’t save inputs for a run. Use Check inputs when you’re ready to continue.</span>
              <Button size="sm" disabled={locked} onClick={() => onValidate('shadow')}>Check only</Button>
            </div>
          </details>
        )}
      </div>
    </section>
  );
}
