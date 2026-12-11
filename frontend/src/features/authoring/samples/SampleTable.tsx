import { flexRender, getCoreRowModel, useReactTable, type ColumnDef } from '@tanstack/react-table';
import { useVirtualizer } from '@tanstack/react-virtual';
import { ArrowDown, Plus, Trash2 } from 'lucide-react';
import { useMemo, useRef, useState, type ClipboardEvent, type KeyboardEvent } from 'react';
import type { SampleColumn } from '../../../contracts/schemaContract';
import type { DraftSampleRow } from '../../../contracts/types';
import { Button } from '../../../components/ui/button';
import { Dialog, DialogContent, DialogDescription, DialogTitle } from '../../../components/ui/dialog';

export interface SampleCellEdit { row_id: string; column: string; value: string }

export function SampleTable({
  rows,
  columns,
  onEdit,
  onAdd,
  onRemove,
  onFillDown,
}: {
  rows: DraftSampleRow[];
  columns: SampleColumn[];
  onEdit: (edit: SampleCellEdit) => void;
  onAdd: () => void;
  onRemove: (rowIds: string[]) => void;
  onFillDown: (rowIds: string[], column: string, value: string) => void;
}) {
  const [filter, setFilter] = useState('');
  const [descending, setDescending] = useState(false);
  const [active, setActive] = useState<SampleCellEdit | null>(null);
  const [fillOpen, setFillOpen] = useState(false);
  const scrollRef = useRef<HTMLDivElement>(null);
  const visibleRows = useMemo(() => {
    const filtered = rows.filter((row) => Object.values(row.cells).some((value) => value.toLowerCase().includes(filter.toLowerCase())));
    return [...filtered].sort((left, right) => {
      const result = (left.cells.sample ?? left.row_id).localeCompare(right.cells.sample ?? right.row_id);
      return descending ? -result : result;
    });
  }, [rows, filter, descending]);
  const tableColumns = useMemo<ColumnDef<DraftSampleRow>[]>(() => [
    {
      id: 'row_id',
      header: '# / stable row',
      cell: ({ row }) => <span className="metric text-ink-muted" title={row.original.row_id}>{row.original.row_id.slice(0, 10)}</span>,
    },
    ...columns.map<ColumnDef<DraftSampleRow>>((column) => ({
      id: column.key,
      header: () => <span title={column.description ?? undefined}>{column.label}{column.required && <span className="text-status-failed"> *</span>}<span className="block font-mono font-normal">{column.kind}</span></span>,
      cell: ({ row }) => {
        const value = row.original.cells[column.key] ?? '';
        const sample = row.original.cells.sample || row.original.row_id;
        return (
          <input
            className={`h-7 w-full min-w-36 rounded-md border border-border-strong bg-surface px-1.5 font-mono text-xs ${column.kind === 'string' ? '' : 'text-right tnum'}`}
            value={value}
            readOnly={column.readOnly}
            placeholder={value === '' ? '<"">' : undefined}
            aria-label={`Sample ${sample} ${column.label}`}
            aria-readonly={column.readOnly}
            data-cell={`${row.original.row_id}:${column.key}`}
            onFocus={() => setActive({ row_id: row.original.row_id, column: column.key, value })}
            onChange={(event) => onEdit({ row_id: row.original.row_id, column: column.key, value: event.target.value })}
            onPaste={(event) => handlePaste(event, row.original.row_id, column.key)}
            onKeyDown={(event) => handleKey(event, row.original.row_id, column.key)}
          />
        );
      },
    })),
    {
      id: 'actions', header: '', cell: ({ row }) => <Button variant="ghost" size="icon" className="size-6 min-h-6" aria-label={`Remove ${row.original.cells.sample || row.original.row_id}`} onClick={() => onRemove([row.original.row_id])}><Trash2 aria-hidden="true" size={13} /></Button>,
    },
  ], [columns, onEdit, onRemove]);
  const table = useReactTable({ data: visibleRows, columns: tableColumns, getCoreRowModel: getCoreRowModel(), getRowId: (row) => row.row_id });
  const virtualizer = useVirtualizer({ count: visibleRows.length, getScrollElement: () => scrollRef.current, estimateSize: () => 32, overscan: 12, initialRect: { width: 1_280, height: 416 } });
  const virtualRows = virtualizer.getVirtualItems();

  const focusCell = (rowId: string, column: string) => {
    scrollRef.current?.querySelector<HTMLInputElement>(`[data-cell="${CSS.escape(`${rowId}:${column}`)}"]`)?.focus();
  };
  const handleKey = (event: KeyboardEvent<HTMLInputElement>, rowId: string, column: string) => {
    if (!['ArrowDown', 'ArrowUp', 'ArrowLeft', 'ArrowRight'].includes(event.key)) return;
    event.preventDefault();
    const rowIndex = visibleRows.findIndex((row) => row.row_id === rowId);
    const columnIndex = columns.findIndex((item) => item.key === column);
    const nextRow = event.key === 'ArrowDown' ? rowIndex + 1 : event.key === 'ArrowUp' ? rowIndex - 1 : rowIndex;
    const nextColumn = event.key === 'ArrowRight' ? columnIndex + 1 : event.key === 'ArrowLeft' ? columnIndex - 1 : columnIndex;
    const targetRow = visibleRows[Math.max(0, Math.min(visibleRows.length - 1, nextRow))];
    const targetColumn = columns[Math.max(0, Math.min(columns.length - 1, nextColumn))];
    if (targetRow && targetColumn) focusCell(targetRow.row_id, targetColumn.key);
  };
  const handlePaste = (event: ClipboardEvent<HTMLInputElement>, rowId: string, column: string) => {
    const text = event.clipboardData.getData('text/plain');
    if (!/[\t\r\n]/.test(text)) return;
    event.preventDefault();
    const rowIndex = visibleRows.findIndex((row) => row.row_id === rowId);
    const columnIndex = columns.findIndex((item) => item.key === column);
    text.replace(/\r\n/g, '\n').replace(/\n$/, '').split('\n').forEach((line, rowOffset) => {
      const targetRow = visibleRows[rowIndex + rowOffset];
      if (!targetRow) return;
      line.split('\t').forEach((value, columnOffset) => {
        const targetColumn = columns[columnIndex + columnOffset];
        if (targetColumn && !targetColumn.readOnly) onEdit({ row_id: targetRow.row_id, column: targetColumn.key, value });
      });
    });
  };
  return (
    <section className="panel min-w-0">
      <div className="panel-header">
        <div><h2 className="panel-title">Sample Sheet · {rows.length} rows</h2><p className="m-0 text-xs text-ink-muted">32 px virtual rows · stable row_id · strings preserved until Review</p></div>
        <div className="flex gap-2"><Button size="sm" onClick={onAdd}><Plus aria-hidden="true" size={13} /> Add row</Button><Button size="sm" disabled={!active} onClick={() => setFillOpen(true)}><ArrowDown aria-hidden="true" size={13} /> Fill down</Button></div>
      </div>
      <div className="flex flex-wrap items-center gap-2 border-b border-border-hairline p-2">
        <input className="input max-w-sm" aria-label="Filter samples" placeholder="Filter visible cells…" value={filter} onChange={(event) => setFilter(event.target.value)} />
        <Button size="sm" onClick={() => setDescending(!descending)}>Sort sample {descending ? '↓' : '↑'}</Button>
        <span className="text-xs text-ink-muted">{visibleRows.length} visible · paste TSV across cells · arrow keys navigate</span>
      </div>
      <div ref={scrollRef} className="h-[26rem] overflow-auto" role="region" aria-label="Virtual sample sheet" tabIndex={0}>
        <table className="data-table relative min-w-max">
          <thead className="sticky top-0 z-10">{table.getHeaderGroups().map((group) => <tr key={group.id}>{group.headers.map((header, index) => <th key={header.id} className={index === 0 ? 'sticky left-0 z-20' : ''}>{flexRender(header.column.columnDef.header, header.getContext())}</th>)}</tr>)}</thead>
          <tbody style={{ height: `${virtualizer.getTotalSize()}px`, position: 'relative' }}>
            {virtualRows.map((virtualRow) => {
              const row = table.getRowModel().rows[virtualRow.index];
              return <tr key={row.id} data-row-id={row.original.row_id} className="absolute left-0 top-0 flex w-full" style={{ transform: `translateY(${virtualRow.start}px)`, height: `${virtualRow.size}px` }}>{row.getVisibleCells().map((cell, index) => <td key={cell.id} className={`flex-1 ${index === 0 ? 'sticky left-0 z-[5] w-28 min-w-28 max-w-28 flex-none bg-surface' : index === row.getVisibleCells().length - 1 ? 'w-10 min-w-10 flex-none' : 'min-w-40'}`}>{flexRender(cell.column.columnDef.cell, cell.getContext())}</td>)}</tr>;
            })}
          </tbody>
        </table>
      </div>
      <Dialog open={fillOpen} onOpenChange={setFillOpen}>
        <DialogContent><DialogTitle>Fill down {active?.column}</DialogTitle><DialogDescription className="mt-2 text-sm text-ink-muted">Apply the active cell value to {visibleRows.length} visible row(s), using stable row IDs. Identity edits invalidate pairing confirmation.</DialogDescription><div className="mt-4 flex justify-end gap-2"><Button onClick={() => setFillOpen(false)}>Cancel</Button><Button variant="primary" onClick={() => { if (active) onFillDown(visibleRows.map((row) => row.row_id), active.column, active.value); setFillOpen(false); }}>Apply to {visibleRows.length} row(s)</Button></div></DialogContent>
      </Dialog>
    </section>
  );
}
