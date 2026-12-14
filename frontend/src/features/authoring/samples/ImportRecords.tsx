import { useMemo, useState } from 'react';
import { Button } from '../../../components/ui/button';
import { Dialog, DialogContent, DialogDescription, DialogTitle } from '../../../components/ui/dialog';
import type { WorkbenchSchema } from '../../../contracts/schemaContract';
import type { DraftSampleRow } from '../../../contracts/types';
import { parseSampleTsv, type SampleTsvResult } from '../../../domain/samples/sampleTsv';
import { recordImportIssue } from '../model/draftFeedback';
import type { IntakeState } from '../model/intakeReducer';
import { displayColumns } from './recordSummary';

export function ImportRecords({ schema, state, bindings, maxRows, disabled, appendIssue, onClose, onImport }: {
  schema: WorkbenchSchema;
  state: IntakeState;
  bindings: unknown;
  maxRows: number;
  disabled: boolean;
  appendIssue?: string;
  onClose: () => void;
  onImport: (rows: DraftSampleRow[], replace: boolean) => void;
}) {
  const [replaceAll, setReplaceAll] = useState(false);
  const [preview, setPreview] = useState<{ base: IntakeState; result: SampleTsvResult } | null>(null);
  const count = state.rows.length;
  const replace = count > 0 && replaceAll;
  const hasPairs = state.pairing_confirmation || (Array.isArray(bindings) && bindings.length > 0);
  const result = preview?.result;
  // A save in flight can change the records underneath an open dialog.
  const stale = preview && preview.base !== state;
  const issue = useMemo(() => {
    if (!result || stale) return;
    if (!result.ok) {
      const { row, column, message } = result.issue;
      return [row && `Line ${row}`, column, message].filter(Boolean).join(' · ');
    }
    if (!replace && appendIssue) return appendIssue;
    if (result.rows.length > maxRows) return `This draft accepts up to ${maxRows} records.`;
    if (!replace && count + result.rows.length > maxRows) {
      return `No records were added. To stay within the ${maxRows}-record limit, remove rows or choose Replace all.`;
    }
    return recordImportIssue(schema, state, result.rows, replace, bindings);
  }, [result, stale, count, maxRows, replace, schema, state, bindings, appendIssue]);

  return (
    <Dialog open onOpenChange={onClose}>
      <DialogContent>
        <DialogTitle>Import TSV</DialogTitle>
        <DialogDescription className="my-3 text-sm text-ink-muted">
          Paste a tab-separated table with these column names.
          <code className="mt-2 block whitespace-pre-wrap rounded-lg bg-surface-inset p-3 text-xs text-ink">
            {displayColumns(schema.sampleColumns).map((column) => column.key).join('\t')}
          </code>
        </DialogDescription>
        <label className="label" htmlFor="tsv-import">Table with header</label>
        <textarea
          id="tsv-import"
          aria-invalid={!!issue}
          aria-describedby={issue ? 'tsv-issue' : undefined}
          className="input min-h-36 font-mono text-xs"
          onChange={event => {
            const text = event.target.value;
            setPreview(text ? { base: state, result: parseSampleTsv(text, schema) } : null);
          }}
        />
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
        {issue && <p id="tsv-issue" role="alert" className="notice notice-error mt-2">{issue}</p>}
        {result?.ok && !stale && !issue && (
          <div role="status" className="mt-2 rounded-lg bg-surface-inset p-3 text-sm">
            <strong className="font-medium">
              {count > 0 && `${replace ? 'Replace' : 'Keep'} ${count} ${count === 1 ? 'record' : 'records'} · `}
              Add {result.rows.length} new {result.rows.length === 1 ? 'record' : 'records'}
            </strong>
            <p className="mb-0 mt-1 text-xs text-ink-muted">
              Workflow settings stay the same.{replace && hasPairs && ' Existing file pairings will be cleared.'}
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
