import { useMemo, useState } from 'react';
import { deepEquals } from '@rjsf/utils';
import { Button } from '../../../components/ui/button';
import { Dialog, DialogContent, DialogDescription, DialogTitle } from '../../../components/ui/dialog';
import type { WorkbenchSchema } from '../../../contracts/schemaContract';
import type { DraftSampleRow } from '../../../contracts/types';
import { recordImportIssue } from '../model/draftFeedback';
import type { IntakeState } from '../model/intakeReducer';
import { mapImport, readImport } from './columnMapping';
import { compareRecords, displayColumns } from './recordSummary';

function examples(items: number[] | string[], label?: string) {
  const prefix = label ? `${label}${items.length === 1 ? '' : 's'} ` : '';
  return prefix + items.slice(0, 3).join(', ') + (items.length > 3 ? '…' : '');
}

export function ImportRecords({ schema, state, samples, bindings, maxRows, disabled, appendIssue, onClose, onImport }: {
  schema: WorkbenchSchema;
  state: IntakeState;
  samples: ReadonlyMap<string, number> | null;
  bindings: unknown;
  maxRows: number;
  disabled: boolean;
  appendIssue?: string;
  onClose: () => void;
  onImport: (rows: DraftSampleRow[], replace: boolean) => void;
}) {
  const [replaceAll, setReplaceAll] = useState(false);
  const [preview, setPreview] = useState<{ base: IntakeState; waiting: boolean; source: ReturnType<typeof readImport> } | null>(null);
  const count = state.rows.length;
  const replace = count > 0 && replaceAll;
  const hasPairs = state.pairing_confirmation || (Array.isArray(bindings) && bindings.length > 0);
  const columns = displayColumns(schema.sampleColumns);
  const source = preview?.source;
  const mapping = source && 'targets' in source ? source : null;
  const ignored = mapping?.targets.filter(target => target === null).length ?? 0;
  const result = useMemo(() => source && 'targets' in source ? mapImport(source, schema) : source, [source, schema]);
  // A paste while paused can use the first saved revision if nothing changed.
  // Once reviewed, every later revision requires explicit review again.
  if (preview?.waiting && !disabled) {
    setPreview({ ...preview, waiting: false, base: deepEquals(preview.base, state) ? state : preview.base });
  }
  const stale = preview && !preview.waiting && preview.base !== state;
  const issue = useMemo(() => {
    if (!result || stale) return;
    if (!result.ok) {
      const { row, column, message } = result.issue;
      const field = schema.sampleColumns.find(item => item.key === column);
      return [row && `Line ${row}`, field?.key, message].filter(Boolean).join(' · ');
    }
    if (!replace && appendIssue) return appendIssue;
    if (result.rows.length > maxRows) return `This draft accepts up to ${maxRows} records.`;
    if (!replace && count + result.rows.length > maxRows) {
      return `No records were added. To stay within the ${maxRows}-record limit, remove rows or choose Replace all.`;
    }
    return recordImportIssue(schema, state, result.rows, replace, bindings);
  }, [result, stale, count, maxRows, replace, schema, state, bindings, appendIssue]);
  const diff = useMemo(() => {
    if (replace && result?.ok && !preview?.waiting && !stale && !issue) return compareRecords(schema.sampleColumns, state.rows, result.rows, samples);
  }, [replace, result, preview?.waiting, stale, issue, schema, state.rows, samples]);

  return (
    <Dialog open onOpenChange={onClose}>
      <DialogContent>
        <DialogTitle>Import TSV</DialogTitle>
        <DialogDescription className="my-3 text-sm text-ink-muted">
          Paste a tab-separated table. If the headers differ, match them below.
          <code className="mt-2 block whitespace-pre-wrap rounded-lg bg-surface-inset p-3 text-xs text-ink [overflow-wrap:anywhere]">
            {columns.map((column) => column.key).join('\t')}
          </code>
        </DialogDescription>
        <label className="label" htmlFor="tsv-import">Table with header</label>
        <textarea
          id="tsv-import"
          aria-invalid={!!issue}
          aria-describedby={issue ? 'tsv-issue' : undefined}
          wrap="off"
          className={`input font-mono text-xs [tab-size:10] ${mapping ? 'h-20' : 'min-h-36'}`}
          onChange={event => {
            const text = event.target.value;
            setPreview(text ? { base: state, waiting: disabled, source: readImport(text, schema) } : null);
          }}
        />
        {mapping && preview && (
          <fieldset className="mt-3 min-w-0 space-y-1.5" disabled={!!stale} aria-describedby={issue ? 'tsv-issue' : undefined}>
            <legend className="text-sm font-medium">Match columns</legend>
            <div className="grid grid-cols-[2fr_3fr] gap-3 text-xs text-ink-muted">
              <span>TSV column</span><span>Workflow field · * required</span>
            </div>
            {mapping.headers.map((header, index) => {
              const target = mapping.targets[index];
              const name = /[/\\]/.test(header) || !header.trim() ? `Column ${index + 1}` : header;
              return (
                <label key={header} className="grid grid-cols-[minmax(0,2fr)_minmax(0,3fr)] items-center gap-3">
                  <span className="whitespace-pre-wrap font-mono text-xs [overflow-wrap:anywhere]">{name}</span>
                  <select className="input min-w-0" aria-label={`Map ${name}`}
                    value={target === null ? 'ignore' : target ? `field:${target}` : ''}
                    onChange={event => {
                      const value = event.target.value;
                      const targets = [...mapping.targets];
                      targets[index] = value === 'ignore' ? null : value.slice('field:'.length);
                      setPreview({ ...preview, source: { ...mapping, targets } });
                    }}>
                    <option value="">Choose field</option>
                    {columns.map(({ key, required }) => (
                      <option key={key} value={`field:${key}`} disabled={key !== target && mapping.targets.includes(key)}>
                        {key}{required && ' *'}
                      </option>
                    ))}
                    <option value="ignore">Ignore column</option>
                  </select>
                </label>
              );
            })}
          </fieldset>
        )}
        {count > 0 && (
          <fieldset className="mt-2 flex flex-wrap gap-x-5 text-sm">
            <legend className="sr-only">Import mode</legend>
            <label className="flex min-h-8 cursor-pointer items-center gap-2">
              <input type="radio" name="tsv-mode" className="accent-accent" checked={!replace} onChange={() => setReplaceAll(false)} />
              Append
            </label>
            <label className="flex min-h-8 cursor-pointer items-center gap-2">
              <input type="radio" name="tsv-mode" className="accent-accent" checked={replace} onChange={() => setReplaceAll(true)} />
              Replace all
            </label>
          </fieldset>
        )}
        {disabled && <p role="status" className="mt-2 text-sm text-ink-muted">Import is paused until the current draft is saved.</p>}
        {stale && <p role="alert" className="notice notice-warning mt-2">The draft changed. Review the import again before applying it.</p>}
        {issue && <p id="tsv-issue" role="alert" className={mapping?.targets.includes('') ? 'notice mt-2' : 'notice notice-error mt-2'}>
          {issue}
        </p>}
        {result?.ok && !preview?.waiting && !stale && !issue && (
          <div role="status" className="mt-2 rounded-lg bg-surface-inset p-3 text-sm">
            {diff ? (
              <>
                <strong className="font-medium">
                  Replace {count} {count === 1 ? 'record' : 'records'} with {result.rows.length} {result.rows.length === 1 ? 'record' : 'records'}
                </strong>
                <p className="mb-0 mt-1 tnum">
                  {diff.added.length} added · {diff.removed.length} removed · {diff.edits.length} edited · {diff.unchanged} unchanged
                </p>
                {diff.edits.length + diff.added.length + diff.removed.length > 0 && (
                  <ul aria-label="Change examples" className="my-2 list-none space-y-1 p-0 text-xs [overflow-wrap:anywhere]">
                    {diff.edits.slice(0, 2).map(({ record, line, fields }) => (
                      <li key={record}>Edited · Record {record} → TSV line {line} · {examples(fields)}</li>
                    ))}
                    {diff.added.length > 0 && <li>Added · {examples(diff.added, 'TSV line')}</li>}
                    {diff.removed.length > 0 && <li>Removed · {examples(diff.removed, 'Record')}</li>}
                  </ul>
                )}
                {diff.hasAmbiguousIds && <p className="my-1 text-xs text-ink-muted">
                  Without a unique sample ID, a changed record counts as one removal and one addition.
                </p>}
              </>
            ) : (
              <strong className="font-medium">
                {count > 0 && `Keep ${count} ${count === 1 ? 'record' : 'records'} · `}
                Add {result.rows.length} new {result.rows.length === 1 ? 'record' : 'records'}
              </strong>
            )}
            <p className="mb-0 mt-1 text-xs text-ink-muted">
              {ignored > 0 && `${ignored} TSV ${ignored === 1 ? 'column' : 'columns'} ignored. `}
              Workflow settings stay the same.{replace && hasPairs && ' Existing file pairings will be cleared.'}
              {replace && state.rows.some(row => row.annotations) && ' Existing sample details will be cleared.'}
            </p>
          </div>
        )}
        <div className="mt-3 flex flex-wrap justify-end gap-2">
          <Button onClick={onClose}>Cancel</Button>
          {stale ? (
            <Button variant="primary" disabled={disabled} onClick={() => { setReplaceAll(false); setPreview({ ...preview, base: state }); }}>
              Review again
            </Button>
          ) : (
            <Button variant={replace ? 'dangerSolid' : 'primary'} disabled={disabled || !result?.ok || !!issue}
              onClick={() => { if (result?.ok) onImport(result.rows, replace); }}>
              {replace ? 'Replace records' : 'Append records'}
            </Button>
          )}
        </div>
      </DialogContent>
    </Dialog>
  );
}
