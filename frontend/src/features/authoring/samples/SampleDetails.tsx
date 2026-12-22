import { deepEquals } from '@rjsf/utils';
import { useVirtualizer } from '@tanstack/react-virtual';
import { useMemo, useRef, useState } from 'react';
import type { IntakeDraftWorkbenchV1 } from '../../../api/generated/models';
import { Button } from '../../../components/ui/button';
import { Dialog, DialogContent, DialogDescription, DialogTitle } from '../../../components/ui/dialog';
import type { DraftSampleRow } from '../../../contracts/types';
import {
  detailKeys, detailLabels, parseDetailTsv, previewDetails, validDetail, type DetailEdits, type DetailKey,
} from '../../../domain/samples/sampleDetails';
import { draftSizeIssue } from '../model/draftFeedback';
import type { IntakeState } from '../model/intakeReducer';

export interface DetailScope {
  rowIds: string[];
  selected: boolean;
}

export function SampleDetails({ draft, state, identity, scope, maxBytes, paused, onApply, onClose }: {
  draft: IntakeDraftWorkbenchV1;
  state: IntakeState;
  identity: string;
  scope: DetailScope;
  maxBytes: number;
  paused: boolean;
  onApply: (rows: DraftSampleRow[]) => void;
  onClose: () => void;
}) {
  const [base] = useState(state.rows);
  const [manual, setManual] = useState<DetailEdits>(new Map());
  const [text, setText] = useState<string | null>(null);
  const stale = useMemo(() => !deepEquals(state.rows, base), [state.rows, base]);
  const positions = useMemo(() => new Map(base.map((row, index) => [row.row_id, index])), [base]);
  const paste = useMemo(() => text
    ? parseDetailTsv(text, base, identity, new Set(scope.rowIds), maxBytes) : null, [text, identity, base, scope, maxBytes]);
  const edits = useMemo(() => {
    if (!paste || 'error' in paste) return manual;
    const merged = new Map(manual);
    for (const [id, values] of paste.edits) merged.set(id, { ...manual.get(id), ...values });
    return merged;
  }, [manual, paste]);
  const review = useMemo(() => previewDetails(base, edits), [base, edits]);
  const pasteError = paste && 'error' in paste ? paste.error : '';
  const issue = useMemo(() => stale ? 'The draft changed. Close Sample details and review the latest records.'
    : pasteError || review.error || (review.changed ? draftSizeIssue(draft, { ...state, rows: review.rows }, maxBytes) : ''),
  [stale, pasteError, review, draft, state, maxBytes]);
  const preview = paste && 'edits' in paste;
  const ids = preview ? scope.rowIds.filter(id => edits.has(id)) : scope.rowIds;
  const scroll = useRef<HTMLDivElement>(null);
  const grid = useVirtualizer({
    count: ids.length, getScrollElement: () => scroll.current, estimateSize: () => 44,
    overscan: 8, initialRect: { width: 1_100, height: 360 },
  });
  const virtual = grid.getVirtualItems();
  const top = virtual[0]?.start ?? 0;
  const bottom = grid.getTotalSize() - (virtual.at(-1)?.end ?? 0);

  function edit(id: string, key: DetailKey, value: string) {
    setManual(previous => new Map(previous).set(id, { ...previous.get(id), [key]: value }));
  }

  return (
    <Dialog open onOpenChange={onClose}>
      <DialogContent className="w-[min(74rem,calc(100vw-2rem))] space-y-3 text-sm max-sm:p-3">
        <DialogTitle>Sample details</DialogTitle>
        <DialogDescription className="text-ink-muted">
          These optional details stay with the draft and run. Display names can repeat. Sample IDs, file pairs and results stay the same.
        </DialogDescription>
        <div className="flex flex-wrap items-center justify-between gap-2">
          <span className="font-medium tnum">{scope.rowIds.length} {scope.selected ? 'selected' : 'visible'} {scope.rowIds.length === 1 ? 'record' : 'records'}</span>
          {text === null ? (
            <Button size="sm" onClick={() => setText('')}>Paste TSV</Button>
          ) : (
            <Button size="sm" onClick={() => { setManual(edits); setText(null); }}>
              {pasteError ? 'Discard paste' : 'Edit cells'}
            </Button>
          )}
        </div>
        {text !== null && (
          <div className="space-y-2">
            <label className="block text-xs text-ink-muted" htmlFor="sample-details-tsv">
              Match by unique sample_id. Omit columns to keep their values. Empty cells clear them.
            </label>
            <code className="block whitespace-pre-wrap text-xs [overflow-wrap:anywhere]">{['sample_id', ...detailKeys].join('\t')}</code>
            <textarea id="sample-details-tsv" aria-label="Sample details TSV" aria-invalid={!!pasteError}
              className="input h-20 font-mono text-xs" wrap="off" value={text}
              onChange={event => setText(event.target.value)} />
          </div>
        )}
        {issue && <p role="alert" className="notice notice-error">{issue}</p>}
        <div ref={scroll} className="max-h-[40dvh] overflow-auto scroll-pl-36 scroll-pt-9 rounded-xl border border-border-hairline"
          role="region" aria-label={preview ? 'Sample details preview' : 'Edit sample details'} tabIndex={0}>
          <table className="data-table min-w-[65rem] table-fixed">
            <thead className="sticky top-0 z-20">
              <tr>
                <th scope="col" className="sticky left-0 w-36">Sample ID</th>
                {detailKeys.map(key => <th key={key} scope="col" title={key}>{detailLabels[key]}</th>)}
              </tr>
            </thead>
            <tbody>
              {top > 0 && <tr aria-hidden="true" style={{ height: top }} />}
              {virtual.map(({ index }) => {
                const id = ids[index];
                const position = positions.get(id)!;
                const row = base[position];
                const sample = row.cells[identity];
                const lane = row.cells.lane_id;
                return (
                  <tr key={id}>
                    <th scope="row" className="sticky left-0 z-10 !h-11">
                      {sample && <span className="block truncate whitespace-pre font-mono text-ink" title={sample}>{sample}</span>}
                      <span className="block truncate tnum" title={lane}>#{position + 1}{lane && ' · ' + lane}</span>
                    </th>
                    {detailKeys.map(key => {
                      const before = row.annotations?.[key] ?? '';
                      const value = edits.get(id)?.[key] ?? before;
                      const changed = before !== value;
                      return (
                        <td key={key} className="!h-11 border-l border-border-hairline !p-0">
                          <input className={`h-full w-full min-w-0 px-2 outline-none focus:ring-2 focus:ring-inset focus:ring-focus-ring aria-invalid:ring-2 aria-invalid:ring-inset aria-invalid:ring-status-failed ${changed ? 'bg-surface-selected' : 'bg-transparent'}`}
                            aria-label={`Record ${position + 1} ${detailLabels[key]}`} aria-invalid={!validDetail(value)}
                            title={changed ? 'Previous value · ' + (before || 'Empty') : value}
                            autoComplete="off" placeholder={changed && !value ? 'Clear' : undefined}
                            value={value} readOnly={text !== null} tabIndex={text !== null ? -1 : undefined}
                            onChange={event => edit(id, key, event.target.value)}
                            onPaste={event => {
                              const pasted = event.clipboardData.getData('text/plain');
                              if (!/[\t\r\n]/.test(pasted)) return;
                              event.preventDefault();
                              setText(pasted);
                            }} />
                        </td>
                      );
                    })}
                  </tr>
                );
              })}
              {bottom > 0 && <tr aria-hidden="true" style={{ height: bottom }} />}
            </tbody>
          </table>
        </div>
        <div className="flex flex-wrap items-center justify-end gap-2">
          <span className="mr-auto text-xs text-ink-muted tnum max-sm:basis-full" role="status">
            {paused ? 'Waiting for the current draft to save.' : issue ? 'No changes applied.'
              : review.changed ? `${review.changed} ${review.changed === 1 ? 'record' : 'records'} will change`
              : 'No changes yet.'}
            {review.cleared > 0 && !paused && !issue && ` · ${review.cleared} ${review.cleared === 1 ? 'field' : 'fields'} cleared`}
          </span>
          <Button onClick={onClose}>Cancel</Button>
          <Button variant="primary" disabled={paused || !!issue || !review.changed} onClick={() => onApply(review.rows)}>
            Apply details
          </Button>
        </div>
      </DialogContent>
    </Dialog>
  );
}
