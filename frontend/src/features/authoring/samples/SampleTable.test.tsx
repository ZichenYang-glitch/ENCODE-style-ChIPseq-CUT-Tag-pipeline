import { fireEvent, render, screen } from '@testing-library/react';
import userEvent from '@testing-library/user-event';
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { SampleTable } from './SampleTable';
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
});
afterEach(() => { vi.restoreAllMocks(); });

describe('virtual sample sheet', () => {
  it('virtualizes 96 rows and retains leading zeros and explicit empty R2', () => {
    const { container } = render(<SampleTable rows={rows} columns={columns} onEdit={vi.fn()} onAdd={vi.fn()} onRemove={vi.fn()} onFillDown={vi.fn()} />);
    expect(screen.getByText('Sample Sheet · 96 rows')).toBeInTheDocument();
    expect(container.querySelectorAll('tbody tr').length).toBeLessThan(96);
    expect(screen.getByLabelText('Sample 001 Sample')).toHaveValue('001');
    expect(screen.getByLabelText('Sample 001 R2')).toHaveAttribute('placeholder', '<"">');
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
});
