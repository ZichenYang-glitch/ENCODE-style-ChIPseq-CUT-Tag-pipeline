import { act, fireEvent, render, screen, waitFor } from '@testing-library/react';
import userEvent from '@testing-library/user-event';
import { useState } from 'react';
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { SampleTable, type SampleCellIssue } from './SampleTable';
import type { SampleColumn } from '../../../contracts/schemaContract';
import type { DraftSampleRow } from '../../../contracts/types';
import { renderWithProviders } from '../../../test/test-utils';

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

describe('draft reference selection', () => {
  const reference = { ...columns[0], key: 'reference_id', label: 'Reference' };
  const source = { workflow_id: 'alpha', version: 'contract-1' };
  const choose = { name: 'Choose reference' };
  const available = { name: 'Shared', reference_profile_revision_id: 'Rev-B.02', ready: true };
  const useRevision = { name: 'Use revision Rev-B.02' };

  function setup() {
    const request = vi.fn();
    vi.stubGlobal('fetch', request);
    const props = {
      rows: rows.slice(0, 2).map(row => ({ ...row, cells: { ...row.cells, reference_id: 'old' } })),
      columns: [columns[0], reference], referenceSource: source,
      onEdit: vi.fn(), onAdd: vi.fn(), onRemove: vi.fn(), onFillDown: vi.fn(),
    };
    const { rerender } = renderWithProviders(<SampleTable {...props} />);
    return { user: userEvent.setup(), props, request, rerender };
  }
  afterEach(() => { vi.unstubAllGlobals(); });

  it.each([
    ['ArrowDown', 'S0 Sample', 'S1 Sample'],
    ['ArrowUp', 'S1 Sample', 'S0 Sample'],
    ['ArrowRight', 'S0 Sample', 'S0 Reference'],
    ['ArrowLeft', 'S0 Reference', 'S0 Sample'],
  ])('leaves %s to the IME and resumes cell navigation after composition', async (key, from, to) => {
    const { user, props } = setup();
    const cell = screen.getByLabelText<HTMLInputElement>(`Sample ${from}`);
    await user.click(cell);
    const caret = key === 'ArrowLeft' ? 0 : cell.value.length;
    cell.setSelectionRange(caret, caret);
    fireEvent.compositionStart(cell);
    expect(fireEvent.keyDown(cell, { key, isComposing: true })).toBe(true);
    expect(cell).toHaveFocus();
    expect(cell.selectionStart).toBe(caret);
    fireEvent.compositionEnd(cell);
    await user.keyboard(`{${key}}`);
    expect(screen.getByLabelText(`Sample ${to}`)).toHaveFocus();
    expect(props.onEdit).not.toHaveBeenCalled();
  });

  it('keeps the reference filter and focus on composing Escape', async () => {
    const { user, props, request } = setup();
    request.mockResolvedValueOnce(Response.json({ profiles: [available] }));
    await user.click(screen.getByLabelText('Sample S0 Reference'));
    const trigger = screen.getByRole('button', choose);
    await user.click(trigger);
    const filter = await screen.findByRole('searchbox', { name: 'Filter loaded references' });
    await user.type(filter, '参考');
    fireEvent.compositionStart(filter);
    expect(fireEvent.keyDown(filter, { key: 'Escape', isComposing: true })).toBe(true);
    expect(trigger).toHaveAttribute('aria-expanded', 'true');
    expect(filter).toHaveFocus();
    expect(filter).toHaveValue('参考');
    fireEvent.compositionEnd(filter);
    await user.keyboard('{Escape}');
    expect(trigger).toHaveAttribute('aria-expanded', 'false');
    expect(trigger).toHaveFocus();
    expect(props.onEdit).not.toHaveBeenCalled();
  });

  it('selects one exact revision across pages by keyboard and edits only the sorted target', async () => {
    const { user, props, request } = setup();
    request.mockResolvedValueOnce(Response.json({
      profiles: [
        { ...available, reference_profile_revision_id: 'rev-a', ready: false },
        { ...available, reference_profile_revision_id: 'Rev-B.01' },
      ],
      next_cursor: '4', complete: false,
    })).mockResolvedValueOnce(Response.json({ profiles: [available], complete: true }));
    await user.click(screen.getByRole('button', { name: 'Sort sample ↑' }));
    await user.click(screen.getByLabelText('Sample S1 Sample'));
    expect(screen.queryByRole('button', choose)).toBeNull();
    await user.keyboard('{ArrowRight}');
    const cell = screen.getByLabelText('Sample S1 Reference');
    expect(cell).toHaveFocus();
    fireEvent.compositionStart(cell);
    expect(fireEvent.keyDown(cell, { key: 'ArrowDown', altKey: true, isComposing: true })).toBe(true);
    expect(cell).toHaveFocus();
    expect(screen.getByRole('button', choose)).toHaveAttribute('aria-expanded', 'false');
    expect(request).not.toHaveBeenCalled();
    fireEvent.compositionEnd(cell);
    await user.keyboard('{Alt>}{ArrowDown}{/Alt}');
    expect(await screen.findByText('Unavailable')).toBeVisible();
    expect(screen.queryByRole('button', { name: 'Use revision rev-a' })).toBeNull();
    expect(screen.getByRole('button', { name: 'Use revision Rev-B.01' })).toBeVisible();
    await user.tab();
    await user.tab();
    expect(screen.getByRole('searchbox', { name: 'Filter loaded references' })).toHaveFocus();
    await user.keyboard('b.02');
    expect(request).toHaveBeenCalledTimes(1);
    await user.tab();
    await user.tab();
    expect(screen.getByRole('button', { name: 'Load more' })).toHaveFocus();
    await user.keyboard('{Enter}');
    const select = await screen.findByRole('button', useRevision);
    expect(screen.queryByRole('button', { name: /Copy revision/ })).toBeNull();
    expect(props.onEdit).not.toHaveBeenCalled();
    await user.tab();
    await user.tab();
    await user.tab();
    expect(select).toHaveFocus();
    await user.keyboard('{Enter}');
    expect(props.onEdit).toHaveBeenCalledTimes(1);
    expect(props.onEdit).toHaveBeenCalledWith({ row_id: 'row-1', column: 'reference_id', value: 'Rev-B.02' });
    expect(screen.getByLabelText('Sample S0 Reference')).toHaveValue('old');
    expect(screen.getByRole('button', choose)).toHaveFocus();
    expect(request.mock.calls.map(([url]) => url)).toEqual([
      '/api/v1/workflows/alpha/reference-profiles', '/api/v1/workflows/alpha/reference-profiles?cursor=4',
    ]);
  });

  it('closes without editing on cancel, Escape, row change or a different source', async () => {
    const { user, props, request, rerender } = setup();
    request.mockImplementation(() => Promise.resolve(Response.json({ profiles: [available] })));
    await user.click(screen.getByLabelText('Sample S0 Reference'));
    async function open() {
      await user.click(screen.getByRole('button', choose));
      return screen.findByRole('button', useRevision);
    }
    await open();
    await user.click(screen.getByRole('button', { name: 'Cancel' }));
    expect(screen.getByRole('button', choose)).toHaveFocus();
    await open();
    await user.click(screen.getByRole('searchbox', { name: 'Filter loaded references' }));
    await user.keyboard('{Escape}');
    expect(screen.queryByRole('button', useRevision)).toBeNull();
    const previous = await open();
    await user.click(screen.getByLabelText('Sample S1 Reference'));
    expect(previous).not.toBeInTheDocument();
    fireEvent.click(previous);
    for (const referenceSource of [{ ...source, version: 'contract-2' }, { workflow_id: 'beta', version: 'contract-2' }]) {
      await open();
      rerender(<SampleTable {...props} referenceSource={referenceSource} />);
      expect(screen.queryByRole('button', useRevision)).toBeNull();
    }
    expect(props.onEdit).not.toHaveBeenCalled();
  });

  it('offers no chooser for a fixed column or a table without a reference source', async () => {
    const { user, props, request, rerender } = setup();
    rerender(<SampleTable {...props} columns={[columns[0], { ...reference, readOnly: true }]} />);
    await user.click(screen.getByLabelText('Sample S0 Reference'));
    expect(screen.queryByRole('button', choose)).toBeNull();
    rerender(<SampleTable {...props} referenceSource={undefined} />);
    await user.click(screen.getByLabelText('Sample S1 Reference'));
    expect(screen.queryByRole('button', choose)).toBeNull();
    expect(request).not.toHaveBeenCalled();
  });
});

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

describe('editing selected records', () => {
  const records = ['Alpha', 'Beta', 'Alpine', 'Delta'].map((sample, index) => ({
    row_id: `id-${index}`, cells: { sample, tag: index === 1 ? '007' : 'A' },
  }));
  const fields = [{ ...columns[0], readOnly: true }, { ...columns[1], key: 'tag', label: 'Tag' }];
  const pick = (record: number) => screen.getByLabelText(`Select record ${record} for editing`);
  const button = (name: string) => screen.getByRole('button', { name });

  it('keeps checked IDs through sorting, drops hidden IDs and selects only matching records', async () => {
    const user = userEvent.setup();
    const onFillDown = vi.fn();
    render(<SampleTable rows={records} columns={fields} onEdit={vi.fn()} onAdd={vi.fn()} onRemove={vi.fn()} onFillDown={onFillDown} />);
    await user.click(pick(1));
    await user.click(pick(4));
    await user.click(button('Sort sample ↑'));
    expect(pick(1)).toBeChecked();
    expect(pick(4)).toBeChecked();
    const filter = screen.getByLabelText('Filter records');
    await user.type(filter, 'Al');
    expect(screen.getByRole('status')).toHaveTextContent('1 of 2 selected for editing');
    const all = screen.getByLabelText('Select all 2 visible records for editing');
    expect(all).toBePartiallyChecked();
    await user.click(all);
    expect(all).toBeChecked();
    await user.click(screen.getByLabelText('Sample Alpha Tag'));
    await user.click(button('Edit selected'));
    expect(screen.getByLabelText('Column')).toHaveValue('tag');
    expect(screen.getAllByRole('option').map(item => item.textContent)).toEqual(['Choose a column', 'Tag · tag']);
    const input = screen.getByLabelText('Value · string') as HTMLInputElement;
    expect(Array.from(input.list!.options, item => item.value)).toEqual(['A', '007']);
    await user.type(input, '007');
    await user.click(button('Apply to 2 records'));
    expect(onFillDown).toHaveBeenCalledTimes(1);
    expect(onFillDown).toHaveBeenCalledWith(['id-2', 'id-0'], 'tag', '007');
    await user.clear(filter);
    expect(pick(4)).not.toBeChecked();
    expect(pick(2)).not.toBeChecked();
    await user.click(button('Clear selection'));
    expect(button('Fill down')).toBeEnabled();
  });

  it('resets the pending value on a column change and cancels without touching the draft', async () => {
    const user = userEvent.setup();
    const onFillDown = vi.fn();
    const onEdit = vi.fn();
    const props = {
      columns: [...fields, { ...fields[1], key: 'count', kind: 'integer' as const, label: 'Count' }],
      onEdit, onAdd: vi.fn(), onRemove: vi.fn(), onFillDown,
    };
    const { rerender } = render(<SampleTable {...props} rows={records} />);
    await user.click(pick(2));
    await user.click(button('Edit selected'));
    const column = screen.getByLabelText('Column');
    await user.selectOptions(column, 'count');
    await user.type(screen.getByLabelText('Value · integer'), '1.5');
    expect(screen.getByRole('alert')).toHaveTextContent('requires an integer');
    expect(button('Apply to 1 record')).toBeDisabled();
    await user.selectOptions(column, 'tag');
    expect(screen.getByLabelText('Value · string')).toHaveValue('');
    await user.type(screen.getByLabelText('Value · string'), 'new');
    await user.click(button('Cancel'));
    expect(button('Edit selected')).toHaveFocus();
    await act(async () => rerender(<SampleTable {...props} rows={records.slice(2)} />));
    expect(screen.getByRole('status')).toHaveTextContent('0 of 2 selected');
    expect(onEdit).not.toHaveBeenCalled();
    expect(onFillDown).not.toHaveBeenCalled();
  });

  it('shows active cell guidance with enum quick-select and keeps technical regex in details', async () => {
    const user = userEvent.setup();
    const onEdit = vi.fn();
    const guidedColumns: SampleColumn[] = [
      { key: 'sample_id', label: 'sample_id', description: null, required: true, kind: 'string', enumValues: null, defaultValue: '', readOnly: false },
      { key: 'library_id', label: 'library_id', description: null, required: true, kind: 'string', enumValues: null, defaultValue: '', readOnly: false },
      { key: 'strandedness', label: 'strandedness', description: null, required: true, kind: 'string', enumValues: ['forward', 'reverse', 'unstranded', 'auto'], defaultValue: '', readOnly: false },
    ];
    const guidedRows: DraftSampleRow[] = [
      { row_id: 'row-1', cells: { sample_id: 'S1', library_id: '', strandedness: '' } },
    ];
    const issues = new Map<string, SampleCellIssue>([
      ['row-1:library_id', {
        severity: 'error',
        code: 'pattern',
        message: 'Record 1 · library_id is required.',
        hint: 'Focus this cell to enter a local identifier.',
        details: 'Pattern: ^[A-Za-z0-9][A-Za-z0-9_.-]{0,127}$',
      }],
      ['row-1:strandedness', {
        severity: 'error',
        code: 'enum',
        message: 'Record 1 · strandedness is required.',
        hint: 'Choose one of: forward, reverse, unstranded, auto (use auto to detect strandedness from reads).',
      }],
    ]);

    render(
      <SampleTable
        rows={guidedRows}
        columns={guidedColumns}
        cellIssues={issues}
        onEdit={onEdit}
        onAdd={vi.fn()}
        onRemove={vi.fn()}
        onFillDown={vi.fn()}
      />,
    );

    await user.click(screen.getByLabelText('Sample S1 library_id'));
    const guidance = screen.getByRole('region', { name: 'Active cell guidance' });
    expect(guidance).toHaveTextContent('Record 1 · library_id is required.');
    expect(guidance).toHaveTextContent('Focus this cell to enter a local identifier.');
    expect(guidance.querySelector('details')).not.toHaveAttribute('open');

    await user.click(screen.getByLabelText('Sample S1 strandedness'));
    await user.click(screen.getByRole('button', { name: 'auto (auto-detect)' }));
    expect(onEdit).toHaveBeenCalledWith({ row_id: 'row-1', column: 'strandedness', value: 'auto' });
  });
});
