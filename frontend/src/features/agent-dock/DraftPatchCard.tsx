import { useEffect, useMemo, useRef, useState } from 'react';
import { ArrowLeft, ArrowUpRight, Check, FileDiff, ShieldCheck } from 'lucide-react';
import { ApiError } from '../../api/fetcher';
import type { DraftAgentContext } from '../../app/agent-context';
import { Button } from '../../components/ui/button';
import type { PatchDiffRow } from '../authoring/model/intakePatch';

function PairingSummary({ removed, kept }: { removed: string[]; kept: string[] }) {
  const rows = (labels: string[]) => (
    <span className="text-ink-muted">
      {labels.slice(0, 3).join(', ')}{labels.length > 3 && ` and ${labels.length - 3} more`}
    </span>
  );
  return (
    <div className="space-y-2 py-2">
      {removed.length > 0 && (
        <p><strong>Remove {removed.length} current {removed.length === 1 ? 'row' : 'rows'}</strong> · {rows(removed)}</p>
      )}
      {kept.length > 0 && (
        <p><strong>Keep {kept.length} current {kept.length === 1 ? 'row' : 'rows'}</strong> · {rows(kept)}</p>
      )}
      <p className="text-xs leading-relaxed text-ink-muted">
        This preview doesn’t list the new files or the final row count. Ask your agent for the file list and sample assignments before applying.
      </p>
    </div>
  );
}

function FieldChange({ field, locate }: { field: PatchDiffRow; locate?: DraftAgentContext['focusCell'] }) {
  const cell = field.cell;
  return (
    <span className="whitespace-pre-wrap">
      {locate && cell ? (
        <button className="min-h-6 rounded text-left text-ink-muted hover:bg-surface-inset hover:text-ink"
          aria-label={`Locate ${cell.label ?? cell.row_id}.${cell.column}`} onClick={() => locate(cell.row_id, cell.column)}>
          {field.target} <ArrowUpRight size={13} aria-hidden className="inline" />
        </button>
      ) : <span className="text-ink-muted">{field.target}</span>}{' '}
      {field.before !== undefined && <span className="text-ink-muted">{field.before || '""'} → </span>}
      {field.after === undefined ? 'Absent' : field.after || '""'}
    </span>
  );
}

function OrderedChanges({ changes, locate }: { changes: PatchDiffRow[]; locate?: DraftAgentContext['focusCell'] }) {
  const [expanded, setExpanded] = useState(false);
  return (
    <details className="border-t border-border-hairline" onToggle={event => setExpanded(event.currentTarget.open)}>
      <summary className="py-2 font-medium">{changes.length} {changes.length === 1 ? 'change' : 'changes'} in order</summary>
      {expanded && (
        <table className="block w-full text-left font-mono text-xs" aria-label="Changes in order">
          <thead className="sr-only"><tr><th>Target</th><th>Before</th><th>After</th></tr></thead>
          <tbody className="block">
            {changes.map((row) => {
              const cell = row.cell;
              return (
                <tr key={row.id} className="mb-3 grid min-w-0 grid-cols-[minmax(0,1fr)]">
                  <td className="mb-1.5 text-ink">
                    {locate && cell ? (
                      <button className="flex w-full items-center justify-between gap-2 rounded-md px-1 py-1 text-left hover:bg-surface-inset"
                        onClick={() => locate(cell.row_id, cell.column)}>
                        <span>{row.target}</span><ArrowUpRight size={14} aria-hidden className="shrink-0 text-ink-muted" />
                      </button>
                    ) : row.target}
                  </td>
                  {row.before === undefined ? <td className="sr-only">Absent</td> : (
                    <td className={`bg-[var(--hw-tint-failed)] px-2.5 py-2 whitespace-pre-wrap text-status-failed ${row.after === undefined ? 'rounded-md' : 'rounded-t-md'}`}>
                      <span aria-hidden className="mr-2 select-none">−</span>{row.before || '""'}
                    </td>
                  )}
                  {row.after === undefined ? <td className="sr-only">Absent</td> : (
                    <td className={`bg-[var(--hw-tint-published)] px-2.5 py-2 whitespace-pre-wrap text-status-published ${row.before === undefined ? 'rounded-md' : 'rounded-b-md'}`}>
                      <span aria-hidden className="mr-2 select-none">+</span>{row.after || '""'}
                    </td>
                  )}
                </tr>
              );
            })}
          </tbody>
        </table>
      )}
    </details>
  );
}

export function DraftPatchCard({ input, grant, onEdit, onReject, onLocate, onApplied }: {
  input: unknown; grant: DraftAgentContext | null; onEdit?: () => void;
  onReject: () => void; onLocate: () => void; onApplied: () => void;
}) {
  const [state, setState] = useState<'previewed' | 'applying' | 'invalid' | 'conflict'>('previewed');
  const card = useRef<HTMLElement>(null);
  const body = useRef<HTMLDivElement>(null);
  useEffect(() => { body.current?.focus({ preventScroll: true }); }, [state]);
  const checked = useMemo<ReturnType<DraftAgentContext['previewPatch']>>(
    () => grant && !grant.frozen
      ? grant.previewPatch(input)
      : { ok: false, code: 'PATCH_CONTEXT_FORBIDDEN', message: 'This surface is read-only.' },
    [input, grant],
  );
  const review = checked.ok ? checked.diff : null;
  const pairing = review?.pairing;
  const records = review?.records.filter(record => !pairing || record.status !== 'Removed');
  const title = !pairing ? 'Draft changes'
    : pairing.removed.length > 0 && !pairing.kept.length ? 'Replace all sample sheet rows with paired files'
    : 'Add paired files to the sample sheet';
  const canEdit = state === 'previewed' && (checked.ok || checked.code !== 'PATCH_CONTEXT_FORBIDDEN');

  const locate = state === 'previewed' && grant?.focusCell ? (id: string, column: string) => {
    onLocate();
    grant.focusCell?.(id, column);
  } : undefined;

  const apply = async () => {
    if (state !== 'previewed' || !review || !checked.ok || !grant || grant.frozen) return;
    setState('applying');
    try {
      await grant.applyPatch(checked.value);
      // Switching agent slots can dismiss this proposal while the write is pending.
      if (card.current) onApplied();
    } catch (error) {
      setState(error instanceof ApiError && error.status === 409 ? 'conflict' : 'invalid');
    }
  };

  return (
    <article ref={card} className="m-4 flex min-h-0 flex-1 flex-col text-[13px] [overflow-wrap:anywhere]"
      aria-label="Draft Patch Card">
      <header className="flex shrink-0 items-center gap-2 rounded-t-xl border border-b-0 border-border-hairline bg-surface-inset/70 px-3 py-2.5">
        <FileDiff size={16} aria-hidden /><h3 className="flex-1 font-semibold">{title}</h3>
        {review?.total != null && <span className="text-xs text-ink-muted">{review.total} {review.total === 1 ? 'record' : 'records'} after applying</span>}
      </header>
      {state === 'applying' ? (
        <div ref={body} tabIndex={-1} role="status" className="rounded-b-xl border border-border-hairline p-3">Applying all changes to the draft…</div>
      ) : (
        <>
          <div ref={body} tabIndex={0} role="region" aria-label="Proposed changes"
            className="min-h-0 overflow-auto overscroll-contain rounded-b-xl border border-border-hairline px-3 py-2 focus-visible:-outline-offset-2">
            {state === 'previewed' && !checked.ok && <p role="alert" className="notice notice-error">{checked.code} · {checked.message}</p>}
            {state === 'conflict' && (
              <p role="alert" className="notice notice-error">
                Draft conflict (409). This proposal has expired. Close this review and export any local edits.
                Then choose <strong>Load server draft</strong> and request a new proposal.
              </p>
            )}
            {state === 'invalid' && <p role="alert" className="notice notice-error">Could not apply this patch. Check the draft revision and request a new proposal.</p>}
            {review && (
              <>
                {pairing ? (
                  <PairingSummary {...pairing} />
                ) : (
                  <div className="flex flex-wrap gap-x-3 py-1 text-xs font-medium">
                    <span className="text-ink-muted">Operations</span>
                    {review.removed > 0 && <span className="text-status-failed">{review.removed} removed</span>}
                    {review.added > 0 && <span className="text-status-published">{review.added} added</span>}
                    {review.edits > 0 && <span>{review.edits} {review.edits === 1 ? 'edit' : 'edits'}</span>}
                  </div>
                )}
                {records && records.length > 0 && (
                  <ul aria-label="Final records" className="divide-y divide-border-hairline">
                    {records.map(record => (
                      <li key={record.id} className="py-2">
                        <div className="flex items-baseline justify-between gap-2">
                          <code className="font-medium">{record.label ?? record.id}</code>
                          <span className={`shrink-0 text-xs ${record.status === 'Removed' ? 'text-status-failed' :
                            record.status === 'Added' ? 'text-status-published' : 'text-ink-muted'}`}>{record.status}</span>
                        </div>
                        {record.fields.length > 0 && (
                          <div className="mt-1 flex flex-wrap gap-x-3 gap-y-1 font-mono text-xs">
                            {record.fields.map(field => <FieldChange key={field.id} field={field} locate={locate} />)}
                          </div>
                        )}
                      </li>
                    ))}
                  </ul>
                )}
                {review.other.map(field => (
                  <div key={field.id} className="border-t border-border-hairline py-2 font-mono text-xs">
                    <FieldChange field={field} />
                  </div>
                ))}
                <OrderedChanges changes={review.changes} locate={locate} />
              </>
            )}
          </div>
          <footer className="mt-auto shrink-0 pt-3">
            {checked.ok && <p className="mb-2 flex items-center gap-1.5 text-xs text-ink-muted"><ShieldCheck size={14} aria-hidden /> Draft rev {checked.value.base_revision} only. No run will start.</p>}
            <div className="flex flex-wrap gap-2">
              {canEdit && onEdit && (
                <Button variant="ghost" onClick={onEdit}><ArrowLeft aria-hidden size={15} /> Back to edit</Button>
              )}
              <Button className="min-w-fit flex-1" onClick={onReject}>{state === 'conflict' ? 'Close review' : 'Reject all'}</Button>
              <Button className="min-w-fit flex-1 px-2" variant="primary" disabled={!review || state !== 'previewed' || grant?.frozen}
                onClick={() => void apply()}>
                <Check aria-hidden size={15} /> Apply all to draft
              </Button>
            </div>
          </footer>
        </>
      )}
    </article>
  );
}
