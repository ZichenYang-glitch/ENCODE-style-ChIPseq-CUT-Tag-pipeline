import { useState } from 'react';
import { Button } from '../../../components/ui/button';
import { Dialog, DialogContent, DialogDescription, DialogTitle } from '../../../components/ui/dialog';
import type { WorkbenchSchema } from '../../../contracts/schemaContract';
import type { DraftSampleRow } from '../../../contracts/types';
import { displayColumns } from './recordSummary';
import { parseSampleTsv } from '../../../domain/samples/sampleTsv';

export function ImportRecords({ schema, remaining, disabled, open, setOpen, onAppend }: {
  schema: WorkbenchSchema;
  remaining: number;
  disabled: boolean;
  open: boolean;
  setOpen: (open: boolean) => void;
  onAppend: (rows: DraftSampleRow[]) => void;
}) {
  const [tsv, setTsv] = useState('');
  const [issue, setIssue] = useState('');
  const append = () => {
    const result = parseSampleTsv(tsv, schema);
    if (!result.ok) {
      const { row, column, message } = result.issue;
      setIssue([row && `Line ${row}`, column, message].filter(Boolean).join(' · '));
      return;
    }
    if (result.rows.length > remaining) {
      setIssue(`Only ${remaining} more records fit in this draft. No records were added.`);
      return;
    }
    onAppend(result.rows);
    setTsv('');
    setIssue('');
    setOpen(false);
  };
  return (
    <Dialog open={open} onOpenChange={setOpen}>
      <DialogContent>
        <DialogTitle>Import TSV</DialogTitle>
        <DialogDescription className="my-3 text-sm text-ink-muted">
          Paste a tab-separated table with a header. The workflow accepts these columns.
          <code className="mt-2 block whitespace-pre-wrap rounded-lg bg-surface-inset p-3 text-xs text-ink">
            {displayColumns(schema.sampleColumns).map((column) => column.key).join('\t')}
          </code>
        </DialogDescription>
        <label className="label" htmlFor="tsv-import">Table with header</label>
        <textarea
          id="tsv-import"
          className="input min-h-36 font-mono text-xs"
          value={tsv}
          onChange={(event) => { setTsv(event.target.value); setIssue(''); }}
        />
        {issue && <p role="alert" className="notice notice-error mt-2">{issue}</p>}
        <div className="mt-3 flex flex-wrap justify-end gap-2">
          <Button onClick={() => setOpen(false)}>Cancel</Button>
          <Button variant="primary" disabled={!tsv || disabled} onClick={append}>Validate &amp; append TSV</Button>
        </div>
      </DialogContent>
    </Dialog>
  );
}
