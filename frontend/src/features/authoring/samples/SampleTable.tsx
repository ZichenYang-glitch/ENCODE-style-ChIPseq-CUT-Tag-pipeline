import {
  flexRender,
  getCoreRowModel,
  useReactTable,
  type CellContext,
  type ColumnDef,
  type HeaderContext,
} from '@tanstack/react-table';
import { useVirtualizer } from '@tanstack/react-virtual';
import { ArrowDown, Plus, Search, Trash2 } from 'lucide-react';
import { useCallback, useEffect, useMemo, useRef, useState, type ClipboardEvent, type KeyboardEvent } from 'react';
import type { SampleColumn } from '../../../contracts/schemaContract';
import type { DraftSampleRow } from '../../../contracts/types';
import { Button } from '../../../components/ui/button';
import { Dialog, DialogContent, DialogDescription, DialogTitle } from '../../../components/ui/dialog';
import { StatusGlyph } from '../../../components/scientific/StatusPill';

export interface SampleCellEdit { row_id: string; column: string; value: string }
export interface SampleFocusTarget { row_id: string; column: string; nonce: number }
export interface SampleCellIssue { severity: 'error' | 'warning'; message: string; code: string }

interface ActiveSampleCell {
  row_id: string;
  column: string;
}

interface SampleTableMeta {
  cellIssues?: Map<string, SampleCellIssue>;
  onEdit: (edit: SampleCellEdit) => void;
  onRemove: (rowIds: string[]) => void;
  onActivate: (cell: ActiveSampleCell) => void;
  onKeyDown: (event: KeyboardEvent<HTMLInputElement>, rowId: string, column: string) => void;
  onPaste: (event: ClipboardEvent<HTMLInputElement>, rowId: string, column: string) => void;
}

interface SampleColumnMeta {
  sampleColumn?: SampleColumn;
}

function SampleRowIdHeader() {
  return (
    <span className="flex flex-col leading-tight">
      <span># / stable row</span>
      <span className="font-mono text-[10px] font-normal text-ink-muted">immutable ID</span>
    </span>
  );
}

function SampleRowIdCell({ row }: CellContext<DraftSampleRow, unknown>) {
  return (
    <span className="flex w-full items-center justify-between gap-1 font-mono text-[11px] text-ink-muted tnum" title={row.original.row_id}>
      <span className="truncate">{row.original.row_id.slice(0, 10)}</span>
      <span className="text-[10px] opacity-65">{row.index + 1}</span>
    </span>
  );
}

function SampleColumnHeader({ column }: HeaderContext<DraftSampleRow, unknown>) {
  const sampleColumn = (column.columnDef.meta as SampleColumnMeta | undefined)?.sampleColumn;
  if (!sampleColumn) return null;
  return (
    <span className="flex flex-col leading-tight" title={sampleColumn.description ?? undefined}>
      <span className="truncate text-ink">
        {sampleColumn.label}
        {sampleColumn.required && <span className="text-status-failed"> *</span>}
      </span>
      <span className="font-mono text-[10px] font-normal text-ink-muted">
        {sampleColumn.kind}{sampleColumn.readOnly ? ' · const' : ''}
      </span>
    </span>
  );
}

function SampleDataCell({ row, column, table }: CellContext<DraftSampleRow, unknown>) {
  const sampleColumn = (column.columnDef.meta as SampleColumnMeta | undefined)?.sampleColumn;
  const meta = table.options.meta as SampleTableMeta | undefined;
  if (!sampleColumn || !meta) return null;

  const value = row.original.cells[sampleColumn.key] ?? '';
  const sample = row.original.cells.sample || row.original.row_id;
  const issue = meta.cellIssues?.get(`${row.original.row_id}:${sampleColumn.key}`);
  const isNumeric = sampleColumn.kind !== 'string';

  return (
    <div className="relative flex h-full w-full items-center">
      <input
        className={`h-full w-full min-w-36 border-0 px-2 font-mono text-xs text-ink outline-none transition-colors placeholder:italic placeholder:text-ink-muted/80 focus:bg-surface-selected focus:ring-2 focus:ring-inset focus:ring-focus-ring ${
          isNumeric ? 'text-right tnum' : ''
        } ${
          issue?.severity === 'error'
            ? 'bg-[var(--hw-tint-failed)] pr-6 ring-1 ring-inset ring-status-failed'
            : issue?.severity === 'warning'
              ? 'bg-[var(--hw-tint-filtered)] pr-6 ring-1 ring-inset ring-status-filtered'
              : sampleColumn.readOnly
                ? 'bg-surface-inset/50 text-ink-muted'
                : 'bg-transparent'
        }`}
        value={value}
        readOnly={sampleColumn.readOnly}
        placeholder={value === '' ? '<"">' : undefined}
        title={issue ? `${issue.code}: ${issue.message}` : undefined}
        aria-label={`Sample ${sample} ${sampleColumn.label}`}
        aria-readonly={sampleColumn.readOnly}
        aria-invalid={issue?.severity === 'error' ? true : undefined}
        data-cell={`${row.original.row_id}:${sampleColumn.key}`}
        onFocus={() => meta.onActivate({ row_id: row.original.row_id, column: sampleColumn.key })}
        onChange={(event) => meta.onEdit({ row_id: row.original.row_id, column: sampleColumn.key, value: event.target.value })}
        onPaste={(event) => meta.onPaste(event, row.original.row_id, sampleColumn.key)}
        onKeyDown={(event) => meta.onKeyDown(event, row.original.row_id, sampleColumn.key)}
      />
      {issue && (
        <span
          className={`pointer-events-none absolute right-1.5 flex items-center ${issue.severity === 'error' ? 'text-status-failed' : 'text-status-filtered'}`}
          title={`${issue.code}: ${issue.message}`}
        >
          <StatusGlyph status={issue.severity === 'error' ? 'FAILED' : 'FILTERED'} />
        </span>
      )}
    </div>
  );
}

function SampleActionsCell({ row, table }: CellContext<DraftSampleRow, unknown>) {
  const meta = table.options.meta as SampleTableMeta | undefined;
  return (
    <Button
      variant="ghost"
      size="icon"
      className="size-6 min-h-6 text-ink-muted hover:text-status-failed"
      aria-label={`Remove ${row.original.cells.sample || row.original.row_id}`}
      onClick={() => meta?.onRemove([row.original.row_id])}
    >
      <Trash2 aria-hidden="true" size={13} />
    </Button>
  );
}

export function SampleTable({
  rows,
  columns,
  onEdit,
  onAdd,
  onRemove,
  onFillDown,
  focusTarget,
  onFocusHandled,
  cellIssues,
}: {
  rows: DraftSampleRow[];
  columns: SampleColumn[];
  onEdit: (edit: SampleCellEdit) => void;
  onAdd: () => void;
  onRemove: (rowIds: string[]) => void;
  onFillDown: (rowIds: string[], column: string, value: string) => void;
  focusTarget?: SampleFocusTarget | null;
  onFocusHandled?: () => void;
  cellIssues?: Map<string, SampleCellIssue>;
}) {
  const [filter, setFilter] = useState('');
  const [descending, setDescending] = useState(false);
  const [activeCell, setActiveCell] = useState<ActiveSampleCell | null>(null);
  const [fillOpen, setFillOpen] = useState(false);
  const scrollRef = useRef<HTMLDivElement>(null);

  const visibleRows = useMemo(() => {
    const filtered = rows.filter((row) =>
      Object.values(row.cells).some((value) => value.toLowerCase().includes(filter.toLowerCase())),
    );
    return [...filtered].sort((left, right) => {
      const result = (left.cells.sample ?? left.row_id).localeCompare(right.cells.sample ?? right.row_id);
      return descending ? -result : result;
    });
  }, [rows, filter, descending]);

  const activeRow = useMemo(
    () => (activeCell ? rows.find((row) => row.row_id === activeCell.row_id) ?? null : null),
    [activeCell, rows],
  );
  const activeColumn = useMemo(
    () => (activeCell ? columns.find((column) => column.key === activeCell.column) ?? null : null),
    [activeCell, columns],
  );
  const activeValue = activeRow && activeColumn ? (activeRow.cells[activeColumn.key] ?? '') : '';
  const canFillDown = Boolean(activeRow && activeColumn && !activeColumn.readOnly);

  const issueCount = cellIssues?.size ?? 0;

  const focusCell = useCallback((rowId: string, column: string, attempts = 3) => {
    const query = () => scrollRef.current?.querySelector<HTMLInputElement>(`[data-cell="${CSS.escape(`${rowId}:${column}`)}"]`);
    const existing = query();
    if (existing) { existing.focus(); return; }
    if (attempts <= 0) return;
    requestAnimationFrame(() => focusCell(rowId, column, attempts - 1));
  }, []);

  const virtualizer = useVirtualizer({
    count: visibleRows.length,
    getScrollElement: () => scrollRef.current,
    estimateSize: () => 32,
    overscan: 12,
    initialRect: { width: 1_280, height: 416 },
  });

  const handleKey = useCallback((event: KeyboardEvent<HTMLInputElement>, rowId: string, column: string) => {
    if (!['ArrowDown', 'ArrowUp', 'ArrowLeft', 'ArrowRight'].includes(event.key)) return;
    if (event.key === 'ArrowLeft') {
      const { selectionStart, selectionEnd } = event.currentTarget;
      if (selectionStart !== null && (selectionStart !== 0 || selectionEnd !== 0)) return;
    }
    if (event.key === 'ArrowRight') {
      const { selectionStart, selectionEnd, value } = event.currentTarget;
      if (selectionStart !== null && (selectionStart !== value.length || selectionEnd !== value.length)) return;
    }
    event.preventDefault();
    const rowIndex = visibleRows.findIndex((row) => row.row_id === rowId);
    const columnIndex = columns.findIndex((item) => item.key === column);
    const nextRowIndex = Math.max(0, Math.min(visibleRows.length - 1, event.key === 'ArrowDown' ? rowIndex + 1 : event.key === 'ArrowUp' ? rowIndex - 1 : rowIndex));
    const nextColumnIndex = Math.max(0, Math.min(columns.length - 1, event.key === 'ArrowRight' ? columnIndex + 1 : event.key === 'ArrowLeft' ? columnIndex - 1 : columnIndex));
    const targetRow = visibleRows[nextRowIndex];
    const targetColumn = columns[nextColumnIndex];
    if (targetRow && targetColumn) {
      if (event.key === 'ArrowDown' || event.key === 'ArrowUp') virtualizer.scrollToIndex(nextRowIndex, { align: 'auto' });
      focusCell(targetRow.row_id, targetColumn.key);
    }
  }, [visibleRows, columns, focusCell, virtualizer]);

  const handlePaste = useCallback((event: ClipboardEvent<HTMLInputElement>, rowId: string, column: string) => {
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
  }, [visibleRows, columns, onEdit]);

  const tableColumns = useMemo<ColumnDef<DraftSampleRow>[]>(() => [
    {
      id: 'row_id',
      header: SampleRowIdHeader,
      cell: SampleRowIdCell,
    },
    ...columns.map<ColumnDef<DraftSampleRow>>((column) => ({
      id: column.key,
      header: SampleColumnHeader,
      cell: SampleDataCell,
      meta: { sampleColumn: column } satisfies SampleColumnMeta,
    })),
    {
      id: 'actions',
      header: '',
      cell: SampleActionsCell,
    },
  ], [columns]);

  const tableMeta = useMemo<SampleTableMeta>(() => ({
    cellIssues,
    onEdit,
    onRemove,
    onActivate: setActiveCell,
    onKeyDown: handleKey,
    onPaste: handlePaste,
  }), [cellIssues, onEdit, onRemove, handleKey, handlePaste]);

  const table = useReactTable({
    data: visibleRows,
    columns: tableColumns,
    meta: tableMeta,
    getCoreRowModel: getCoreRowModel(),
    getRowId: (row) => row.row_id,
  });
  const virtualRows = virtualizer.getVirtualItems();

  useEffect(() => {
    if (!focusTarget) return;
    const rowIndex = visibleRows.findIndex((row) => row.row_id === focusTarget.row_id);
    if (rowIndex >= 0) {
      virtualizer.scrollToIndex(rowIndex, { align: 'center' });
      focusCell(focusTarget.row_id, focusTarget.column);
    }
    onFocusHandled?.();
  }, [focusTarget, visibleRows, virtualizer, focusCell, onFocusHandled]);

  const cellLayoutClass = (index: number, total: number, stickyBg: string) =>
    index === 0
      ? `sticky left-0 w-32 min-w-32 max-w-32 flex-none border-r border-border-strong px-2.5 ${stickyBg}`
      : index === total - 1
        ? 'w-10 min-w-10 max-w-10 flex-none justify-center px-1'
        : 'min-w-40 flex-1 border-r border-border-hairline p-0';

  return (
    <section className="panel min-w-0 overflow-hidden">
      <div className="panel-header">
        <div className="min-w-0">
          <div className="flex flex-wrap items-center gap-2">
            <h2 className="panel-title">Sample Sheet · {rows.length} rows</h2>
            {issueCount > 0 && (
              <span className="inline-flex items-center gap-1 rounded border px-1.5 py-0.5 text-[11px] font-medium tone-failed text-status-failed">
                <StatusGlyph status="FAILED" />
                <span className="metric">{issueCount} flagged cell(s)</span>
              </span>
            )}
          </div>
          <p className="m-0 text-xs text-ink-muted">32 px virtual rows · stable row_id · strings &amp; &lt;""&gt; preserved until Review</p>
        </div>
        <div className="flex flex-wrap items-center gap-2">
          {activeRow && activeColumn && (
            <span className="hidden metric-chip lg:inline-flex">
              {activeRow.row_id.slice(0, 10)} · {activeColumn.key}
            </span>
          )}
          <Button size="sm" onClick={onAdd}><Plus aria-hidden="true" size={13} /> Add row</Button>
          <Button size="sm" disabled={!canFillDown} onClick={() => setFillOpen(true)}><ArrowDown aria-hidden="true" size={13} /> Fill down</Button>
        </div>
      </div>

      <div className="flex flex-wrap items-center gap-2 border-b border-border-hairline bg-surface-inset/25 px-3 py-2">
        <div className="relative min-w-52 max-w-sm flex-1">
          <Search className="pointer-events-none absolute left-2.5 top-2 text-ink-muted" aria-hidden="true" size={14} />
          <input
            className="input pl-8"
            aria-label="Filter samples"
            placeholder="Filter visible cells…"
            value={filter}
            onChange={(event) => setFilter(event.target.value)}
          />
        </div>
        <Button size="sm" onClick={() => setDescending(!descending)}>Sort sample {descending ? '↓' : '↑'}</Button>
        <span className="ml-auto text-xs text-ink-muted">
          <strong className="metric text-ink">{visibleRows.length}</strong> visible · paste TSV across cells · arrow keys navigate
        </span>
      </div>

      <div ref={scrollRef} className="h-[26rem] overflow-auto bg-surface" role="region" aria-label="Virtual sample sheet" tabIndex={0}>
        <table className="data-table relative block min-w-max">
          <thead className="sticky top-0 z-20 block shadow-[0_1px_0_0_var(--hw-border-strong)]">
            {table.getHeaderGroups().map((group) => (
              <tr key={group.id} className="flex w-full bg-surface-inset">
                {group.headers.map((header, index) => (
                  <th
                    key={header.id}
                    className={`flex h-auto min-h-10 items-center py-1.5 ${
                      index === 0
                        ? 'sticky left-0 z-30 w-32 min-w-32 max-w-32 flex-none border-r border-border-strong bg-surface-inset px-2.5'
                        : index === group.headers.length - 1
                          ? 'w-10 min-w-10 max-w-10 flex-none justify-center px-1'
                          : 'min-w-40 flex-1 border-r border-border-hairline px-2'
                    }`}
                  >
                    {flexRender(header.column.columnDef.header, header.getContext())}
                  </th>
                ))}
              </tr>
            ))}
          </thead>
          <tbody className="block" style={{ height: `${virtualizer.getTotalSize()}px`, position: 'relative' }}>
            {virtualRows.map((virtualRow) => {
              const row = table.getRowModel().rows[virtualRow.index];
              const cells = row.getVisibleCells();
              const striped = virtualRow.index % 2 === 1;
              return (
                <tr
                  key={row.id}
                  data-row-id={row.original.row_id}
                  className={`absolute left-0 top-0 flex w-full border-b border-border-hairline ${striped ? 'bg-surface-inset/20' : 'bg-surface'}`}
                  style={{ transform: `translateY(${virtualRow.start}px)`, height: `${virtualRow.size}px` }}
                >
                  {cells.map((cell, index) => (
                    <td
                      key={cell.id}
                      className={`!h-full !border-b-0 flex items-center ${cellLayoutClass(index, cells.length, striped ? 'z-[5] bg-surface-inset/60' : 'z-[5] bg-surface')}`}
                    >
                      {flexRender(cell.column.columnDef.cell, cell.getContext())}
                    </td>
                  ))}
                </tr>
              );
            })}
          </tbody>
        </table>
        {visibleRows.length === 0 && (
          <div className="empty-state m-4">
            <p className="m-0 font-medium text-ink">No sample rows match the filter.</p>
            <p className="m-0 text-xs">Clear the cell filter or click Add row / import TSV below.</p>
          </div>
        )}
      </div>

      <Dialog open={fillOpen} onOpenChange={setFillOpen}>
        <DialogContent>
          <DialogTitle>Fill down {activeColumn?.key ?? activeCell?.column}</DialogTitle>
          <DialogDescription className="mt-2 text-sm text-ink-muted">
            Apply the active cell value <code className="metric-chip">{activeValue === '' ? '<"">' : activeValue}</code> to{' '}
            <strong className="metric text-ink">{visibleRows.length}</strong> visible row(s), using stable row IDs. Identity edits invalidate pairing confirmation.
          </DialogDescription>
          <div className="mt-4 flex justify-end gap-2">
            <Button onClick={() => setFillOpen(false)}>Cancel</Button>
            <Button
              variant="primary"
              disabled={!canFillDown}
              onClick={() => {
                if (activeRow && activeColumn && !activeColumn.readOnly) {
                  const liveValue = activeRow.cells[activeColumn.key] ?? '';
                  onFillDown(visibleRows.map((row) => row.row_id), activeColumn.key, liveValue);
                }
                setFillOpen(false);
              }}
            >
              Apply to {visibleRows.length} row(s)
            </Button>
          </div>
        </DialogContent>
      </Dialog>
    </section>
  );
}
