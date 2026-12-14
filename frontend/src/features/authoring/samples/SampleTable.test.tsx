import { act, fireEvent, render, screen, waitFor } from '@testing-library/react';
import userEvent from '@testing-library/user-event';
import { useState } from 'react';
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { SampleTable, type SampleCellIssue } from './SampleTable';
import type { SampleColumn } from '../../../contracts/schemaContract';
import type { DraftSampleRow } from '../../../contracts/types';

const columns: SampleColumn[] = [
  { key: 'sample', label: 'Sample', description: null, required: true, kind: 'string', enumValues: null, defaultValue: '', readOnly: false },
  { key: 'fastq_2', label: 'R2', description: null, required: false, kind: 'string', enumValues: null, defaultValue: '', readOnly: false },
];
const rows: DraftSampleRow[] = Array.from({ length: 96 }, (_, index) => ({
  row_id: `row-${index}`, cells: { sample: index === 40 ? '001' : `S${index}`, fastq_2: '' },
}));

beforeEach(() => {
  vi.spyOn(HTMLElement.prototype, 'getBoundingClientRect').mockReturnValue({
    width: 1_280, height: 416, top: 0, left: 0, right: 1_280, bottom: 416, x: 0, y: 0,
    toJSON: () => ({}),
  });
  vi.spyOn(HTMLElement.prototype, 'offsetHeight', 'get').mockReturnValue(416);
  vi.spyOn(HTMLElement.prototype, 'offsetWidth', 'get').mockReturnValue(1_280);
  HTMLElement.prototype.scrollTo = function (options?: ScrollToOptions | number, y?: number) {
    const top = typeof options === 'number' ? (y ?? 0) : (options?.top ?? 0);
    Object.defineProperty(this, 'scrollTop', { value: top, configurable: true, writable: true });
    this.dispatchEvent(new Event('scroll'));
  };
});
afterEach(() => { vi.restoreAllMocks(); });

describe('virtual sample sheet', () => {
  it('virtualizes 96 rows and retains leading zeros and explicit empty R2', () => {
    const { container } = render(<SampleTable rows={rows} columns={columns} onEdit={vi.fn()} onAdd={vi.fn()} onRemove={vi.fn()} onFillDown={vi.fn()} />);
    expect(screen.getByText('96 distinct samples · 96 records')).toBeInTheDocument();
    expect(container.querySelectorAll('tbody tr').length).toBeLessThan(96);
    expect(screen.getByLabelText('Sample 001 Sample')).toHaveValue('001');
    expect(screen.getByLabelText('Sample 001 R2')).toHaveAttribute('placeholder', '<"">');
  });

  it('keeps a sorted identity mounted while typing a value that moves it beyond the visible window', async () => {
    function Harness() {
      const [value, setValue] = useState(rows);
      return <SampleTable rows={value} columns={columns} onEdit={(edit) => setValue((previous) =>
        previous.map((row) => row.row_id === edit.row_id ? { ...row, cells: { ...row.cells, sample: edit.value } } : row)
      )} onAdd={vi.fn()} onRemove={vi.fn()} onFillDown={vi.fn()} />;
    }
    const user = userEvent.setup();
    render(<Harness />);
    const first = screen.getByLabelText('Sample 001 Sample');
    await user.clear(first);
    await user.type(first, 'Z-last');
    expect(first).toHaveFocus();
    expect(first).toHaveValue('Z-last');
    expect(first).toHaveAttribute('data-cell', 'row-40:sample');
  });

  it('edits the stable row_id after sorting, not the visible array position', async () => {
    const user = userEvent.setup();
    const onEdit = vi.fn();
    render(<SampleTable rows={rows.slice(0, 3)} columns={columns} onEdit={onEdit} onAdd={vi.fn()} onRemove={vi.fn()} onFillDown={vi.fn()} />);
    await user.click(screen.getByRole('button', { name: 'Sort sample ↑' }));
    const input = screen.getByLabelText('Sample S2 Sample');
    fireEvent.change(input, { target: { value: '002' } });
    expect(onEdit).toHaveBeenLastCalledWith({ row_id: 'row-2', column: 'sample', value: '002' });
  });

  it('moves cursor inside cell on ArrowLeft/Right until boundary, and focuses offscreen rows via focusTarget', async () => {
    const { rerender } = render(<SampleTable rows={rows} columns={columns} onEdit={vi.fn()} onAdd={vi.fn()} onRemove={vi.fn()} onFillDown={vi.fn()} />);
    const sampleCell = screen.getByLabelText('Sample S0 Sample') as HTMLInputElement;
    const r2Cell = screen.getByLabelText('Sample S0 R2') as HTMLInputElement;
    act(() => sampleCell.focus());
    sampleCell.setSelectionRange(1, 1);
    fireEvent.keyDown(sampleCell, { key: 'ArrowRight' });
    expect(sampleCell).toHaveFocus();
    sampleCell.setSelectionRange(2, 2);
    fireEvent.keyDown(sampleCell, { key: 'ArrowRight' });
    expect(r2Cell).toHaveFocus();

    rerender(<SampleTable rows={rows} columns={columns} focusTarget={{ row_id: 'row-80', column: 'sample', nonce: 1 }} onEdit={vi.fn()} onAdd={vi.fn()} onRemove={vi.fn()} onFillDown={vi.fn()} />);
    await waitFor(() => expect(screen.getByLabelText('Sample S80 Sample')).toHaveFocus());
  });

  it('keeps input DOM node, focus, and caret stable during continuous typing and fills down the live cell value across all 96 rows', async () => {
    const user = userEvent.setup();
    const countColumns: SampleColumn[] = [
      { key: 'sample', label: 'sample', description: null, required: true, kind: 'string', enumValues: null, defaultValue: '', readOnly: false },
      { key: 'fragments', label: 'fragments', description: null, required: true, kind: 'integer', enumValues: null, defaultValue: '12', readOnly: false },
    ];
    let latestRows: DraftSampleRow[] = [];
    const savedSnapshots: DraftSampleRow[][] = [];

    function ControlledHarness() {
      const [draftRows, setDraftRows] = useState<DraftSampleRow[]>(() =>
        Array.from({ length: 96 }, (_, index) => ({
          row_id: `row-${String(index + 1).padStart(3, '0')}`,
          cells: { sample: `S${String(index + 1).padStart(3, '0')}`, fragments: '12' },
        })),
      );
      latestRows = draftRows;
      // Intentionally recreate Map and inline callbacks every render to mirror NewRunPage.
      const freshIssues = new Map<string, SampleCellIssue>();
      return (
        <>
          <SampleTable
            rows={draftRows}
            columns={countColumns}
            cellIssues={freshIssues}
            onEdit={({ row_id, column, value }) => {
              setDraftRows((prev) =>
                prev.map((row) => (row.row_id === row_id ? { ...row, cells: { ...row.cells, [column]: value } } : row)),
              );
            }}
            onAdd={() => undefined}
            onRemove={() => undefined}
            onFillDown={(rowIds, column, value) => {
              const target = new Set(rowIds);
              setDraftRows((prev) => {
                const updated = prev.map((row) => (target.has(row.row_id) ? { ...row, cells: { ...row.cells, [column]: value } } : row));
                savedSnapshots.push(updated);
                return updated;
              });
            }}
          />
          <button type="button" onClick={() => savedSnapshots.push(draftRows)}>Save snapshot</button>
        </>
      );
    }

    render(<ControlledHarness />);
    const firstFragments = screen.getByLabelText('Sample S001 fragments') as HTMLInputElement;
    expect(firstFragments).toHaveValue('12');

    await user.click(firstFragments);
    firstFragments.setSelectionRange(2, 2);
    await user.type(firstFragments, '345');

    // Exact same DOM node must remain mounted, focused, with full typed text and caret at end.
    const afterTyping = screen.getByLabelText('Sample S001 fragments') as HTMLInputElement;
    expect(afterTyping).toBe(firstFragments);
    expect(afterTyping).toHaveFocus();
    expect(afterTyping).toHaveValue('12345');
    expect(afterTyping.selectionStart).toBe(5);
    expect(afterTyping.selectionEnd).toBe(5);

    // Mid-string insertion via keyboard arrow navigation preserves DOM node and caret position.
    await user.keyboard('{ArrowLeft}{ArrowLeft}{ArrowLeft}9');
    expect(screen.getByLabelText('Sample S001 fragments')).toBe(firstFragments);
    expect(afterTyping).toHaveFocus();
    expect(afterTyping).toHaveValue('129345');
    expect(afterTyping.selectionStart).toBe(3);

    // Fill down dialog must preview the live edited value (129345), NOT focus-time 12.
    await user.click(screen.getByRole('button', { name: 'Fill down' }));
    const dialog = screen.getByRole('dialog');
    expect(dialog).toHaveTextContent('129345');
    expect(dialog).not.toHaveTextContent('value 12 to');

    await user.click(screen.getByRole('button', { name: 'Apply to 96 row(s)' }));
    expect(latestRows).toHaveLength(96);
    expect(latestRows.every((row) => row.cells.fragments === '129345')).toBe(true);
    expect(savedSnapshots.at(-1)?.every((row) => row.cells.fragments === '129345')).toBe(true);
  });
});
