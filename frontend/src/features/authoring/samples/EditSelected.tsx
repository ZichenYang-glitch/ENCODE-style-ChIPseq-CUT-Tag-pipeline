import { useId, useMemo, useState } from 'react';
import { Button } from '../../../components/ui/button';
import { Dialog, DialogContent, DialogDescription, DialogTitle } from '../../../components/ui/dialog';
import { PLATFORM_AUTHORING_LIMITS, type SampleColumn } from '../../../contracts/schemaContract';
import type { DraftSampleRow } from '../../../contracts/types';
import { normalizeSampleRows } from '../../../domain/samples/sampleValidation';

export function EditSelected({ columns, initialColumn, rows, records, onClose, onApply }: {
  columns: SampleColumn[];
  initialColumn?: string;
  rows: DraftSampleRow[];
  records: number[];
  onClose: () => void;
  onApply: (column: string, value: string) => void;
}) {
  const count = records.length;
  const [key, setKey] = useState(initialColumn ?? '');
  const [value, setValue] = useState<string | null>(null);
  const column = columns.find(item => item.key === key);
  const listId = useId();
  const existing = useMemo(() => [...new Set(rows.map(row => row.cells[key]).filter(Boolean))], [rows, key]);
  const options = column?.enumValues;
  const hasValue = value !== null && (options ? options.includes(value) : value !== '');
  const check = column && hasValue
    ? normalizeSampleRows([{ row_id: rows[records[0] - 1].row_id, cells: { [key]: value } }], [column], PLATFORM_AUTHORING_LIMITS.max_sample_cell_length)
    : null;

  return (
    <Dialog open onOpenChange={onClose}>
      <DialogContent className="max-w-md">
        <DialogTitle>Edit {count} selected {count === 1 ? 'record' : 'records'}</DialogTitle>
        <DialogDescription className="mt-2 text-sm text-ink-muted">
          <p className="m-0 tnum">{count === 1 ? 'Record' : 'Records'} {records.slice(0, 5).map(n => `#${n}`).join(', ')}{count > 5 && ` and ${count - 5} more`}</p>
          <p className="mb-0 mt-2">Changing these values can invalidate pairing confirmation.</p>
        </DialogDescription>
        <label className="mt-4 block">
          <span className="label">Column</span>
          <select className="input" value={key} onChange={event => { setKey(event.target.value); setValue(null); }}>
            <option value="" disabled>Choose a column</option>
            {columns.map(item => (
              <option key={item.key} value={item.key}>{item.label}{item.label !== item.key && ` · ${item.key}`}</option>
            ))}
          </select>
        </label>
        {column && (
          <label className="mt-3 block">
            <span className="label">Value · {column.kind}</span>
            {options ? (
              <select className="input" value={value === null ? '' : options.indexOf(value)}
                onChange={event => setValue(options[Number(event.target.value)])}>
                <option value="" disabled>Choose a value</option>
                {options.map((item, index) => <option key={index} value={index}>{item || '(empty)'}</option>)}
              </select>
            ) : (
              <>
                <input className="input font-mono" list={listId} autoComplete="off" value={value ?? ''}
                  placeholder={existing.length ? 'Choose or type a value' : 'Type a value'}
                  onChange={event => setValue(event.target.value)} aria-invalid={check && !check.ok ? true : undefined} />
                <datalist id={listId}>{existing.map(item => <option key={item} value={item} />)}</datalist>
              </>
            )}
          </label>
        )}
        {check && !check.ok && <p role="alert" className="mt-2 break-words text-xs text-status-failed">{check.issue.message}</p>}
        <div className="mt-5 flex flex-wrap justify-end gap-2">
          <Button onClick={onClose}>Cancel</Button>
          <Button variant="primary" disabled={!check?.ok} onClick={() => {
            if (column && value !== null && check?.ok) onApply(key, value);
          }}>Apply to {count} {count === 1 ? 'record' : 'records'}</Button>
        </div>
      </DialogContent>
    </Dialog>
  );
}
