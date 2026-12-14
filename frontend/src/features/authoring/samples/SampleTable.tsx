import {
  flexRender,
  getCoreRowModel,
  useReactTable,
  type CellContext,
  type ColumnDef,
  type HeaderContext,
} from '@tanstack/react-table';
import { useVirtualizer } from '@tanstack/react-virtual';
import { ArrowDown, Plus, Search, Trash2, Upload } from 'lucide-react';
import { useCallback, useEffect, useMemo, useRef, useState, type ClipboardEvent, type KeyboardEvent } from 'react';
import type { SampleColumn } from '../../../contracts/schemaContract';
import type { DraftSampleRow } from '../../../contracts/types';
import { Button } from '../../../components/ui/button';
import { Dialog, DialogContent, DialogDescription, DialogTitle } from '../../../components/ui/dialog';
import { StatusGlyph } from '../../../components/scientific/StatusPill';
import { recordSummary, sampleIdentity } from './recordSummary';

export interface SampleCellEdit { row_id: string; column: string; value: string }
export interface SampleFocusTarget { row_id: string; column: string; nonce: number }
export interface SampleCellIssue { severity: 'error' | 'warning'; message: string; code: string }

interface ActiveSampleCell {
  row_id: string;
  column: string;
  sortValue: string;
}

interface SampleTableMeta {
  recordNumbers: Map<string, number>;
  identity: string | null;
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

function SampleRowIdCell({ row, table }: CellContext<DraftSampleRow, unknown>) {
  const meta = table.options.meta as SampleTableMeta;
  return <span className="text-xs text-ink-muted tnum" title={row.original.row_id}>{meta.recordNumbers.get(row.id)}</span>;
}

function SampleColumnHeader({ column }: HeaderContext<DraftSampleRow, unknown>) {
  const sampleColumn = (column.columnDef.meta as SampleColumnMeta | undefined)?.sampleColumn;
  if (!sampleColumn) return null;
  const info = [sampleColumn.description, sampleColumn.key, sampleColumn.kind, sampleColumn.readOnly && 'Read-only'].filter(Boolean).join(' · ');
  return (
    <span className="truncate" title={info}>
      {sampleColumn.label}
      {sampleColumn.required && <span aria-label="required"> *</span>}
      {sampleColumn.readOnly && ' · fixed'}
    </span>
  );
}

function SampleDataCell({ row, column, table }: CellContext<DraftSampleRow, unknown>) {
  const sampleColumn = (column.columnDef.meta as SampleColumnMeta | undefined)?.sampleColumn;
  const meta = table.options.meta as SampleTableMeta | undefined;
  if (!sampleColumn || !meta) return null;

  const value = row.original.cells[sampleColumn.key] ?? '';
  const sample = meta.identity && row.original.cells[meta.identity];
  const label = sample ? `Sample ${sample}` : `Record ${meta.recordNumbers.get(row.id)}`;
  const issue = meta.cellIssues?.get(`${row.original.row_id}:${sampleColumn.key}`);
  const isNumeric = sampleColumn.kind !== 'string';

  return (
    <div className="relative flex h-full w-full items-center">
      <input
        className={`h-full w-full min-w-36 border-0 px-2 font-mono text-xs text-ink outline-none transition-colors placeholder:italic placeholder:text-ink-muted/80 focus:bg-surface-selected focus:ring-2 focus:ring-inset focus:ring-focus-ring ${
          isNumeric ? 'tnum' : ''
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
        placeholder={value === '' && sampleColumn.kind === 'string' && !sampleColumn.required ? '<"">' : undefined}
        title={issue ? `${issue.code}: ${issue.message}` : sampleColumn.description ?? value}
        aria-required={sampleColumn.required}
        aria-label={`${label} ${sampleColumn.label}`}
        aria-readonly={sampleColumn.readOnly}
        aria-invalid={issue?.severity === 'error' ? true : undefined}
        data-cell={`${row.original.row_id}:${sampleColumn.key}`}
        onFocus={() => meta.onActivate({ row_id: row.id, column: sampleColumn.key, sortValue: sample ?? '' })}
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
      className="size-6 min-h-6 opacity-60 hover:text-status-failed hover:opacity-100 focus:opacity-100"
      aria-label={`Remove record ${meta?.recordNumbers.get(row.id)}`}
      onClick={() => meta?.onRemove([row.original.row_id])}
    >
      <Trash2 aria-hidden="true" size={13} />
    </Button>
  );
}

export function SampleTable({
  rows,
  columns,
  description,
  summary,
  maxRows,
  onImport,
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
  description?: string;
  summary?: string;
  maxRows?: number;
  onImport?: () => void;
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

  const identity = sampleIdentity(columns);
  const recordNumbers = useMemo(() => new Map(rows.map((row, index) => [row.row_id, index + 1])), [rows]);
  const visibleRows = useMemo(() => {
    const query = filter.toLowerCase();
    const filtered = rows.filter((row) =>
      !query || Object.values(row.cells).some((value) => value.toLowerCase().includes(query)),
    );
    if (!identity) return filtered;
    // Keep the edited identity in the viewport as its lexical position changes.
    const sortKey = (row: DraftSampleRow) => activeCell?.row_id === row.row_id && activeCell.column === identity
      ? activeCell.sortValue : row.cells[identity] ?? '';
    return filtered.sort((left, right) => {
      const result = sortKey(left).localeCompare(sortKey(right));
      return descending ? -result : result;
    });
  }, [rows, filter, descending, identity, activeCell]);

  const activeRow = useMemo(
    () => (activeCell ? rows.find((row) => row.row_id === activeCell.row_id) ?? null : null),
    [activeCell, rows],
  );
  const activeColumn = useMemo(
    () => (activeCell ? columns.find((column) => column.key === activeCell.column) ?? null : null),
    [activeCell, columns],
  );
  const activeValue = activeRow && activeColumn ? (activeRow.cells[activeColumn.key] ?? '') : '';
  const canFillDown = Boolean(activeRow && activeColumn && !activeColumn.readOnly && visibleRows.includes(activeRow));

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
      header: '#',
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
    identity,
    recordNumbers,
    onEdit,
    onRemove,
    onActivate: setActiveCell,
    onKeyDown: handleKey,
    onPaste: handlePaste,
  }), [cellIssues, recordNumbers, identity, onEdit, onRemove, handleKey, handlePaste]);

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
    if (rowIndex < 0 && filter) {
      setFilter('');
      return;
    }
    const request = requestAnimationFrame(() => {
      if (rowIndex >= 0) {
        virtualizer.scrollToIndex(rowIndex, { align: 'center' });
        focusCell(focusTarget.row_id, focusTarget.column);
      }
      onFocusHandled?.();
    });
    return () => cancelAnimationFrame(request);
  }, [focusTarget, filter, visibleRows, virtualizer, focusCell, onFocusHandled]);

  const cellLayoutClass = (index: number, total: number, stickyBg: string) =>
    index === 0
      ? `sticky left-0 w-12 flex-none justify-center ${stickyBg}`
      : index === total - 1
        ? 'w-10 min-w-10 max-w-10 flex-none justify-center px-1'
        : 'min-w-40 flex-1 !p-0';

  return (
    <section className="min-w-0">
      <div className="mb-3 flex flex-wrap items-center justify-between gap-3">
        <div className="min-w-0 break-words">
          <h2 className="m-0 text-xl font-medium tracking-tight tnum">{summary ?? recordSummary(rows, identity)}</h2>
          {description && <p className="mb-0 mt-1 text-sm text-ink-muted">{description}</p>}
          {issueCount > 0 && <p className="mb-0 mt-1 text-xs text-status-failed">{issueCount} flagged {issueCount === 1 ? 'cell' : 'cells'}</p>}
        </div>
        <div className="flex flex-wrap items-center gap-2">
          {onImport && <Button size="sm" onClick={onImport}><Upload aria-hidden="true" size={14} /> Import TSV</Button>}
          <Button size="sm" variant="primary" disabled={maxRows !== undefined && rows.length >= maxRows} onClick={onAdd}>
            <Plus aria-hidden="true" size={14} /> Add row
          </Button>
        </div>
      </div>
      <div className="mb-2 flex flex-wrap items-center gap-2">
        <div className="relative min-w-40 max-w-xs flex-1">
          <Search className="pointer-events-none absolute top-1/2 left-2.5 -translate-y-1/2 text-ink-muted" aria-hidden="true" size={14} />
          <input
            type="search"
            className="input !pl-8"
            aria-label="Filter records"
            placeholder="Filter records"
            value={filter}
            onChange={(event) => setFilter(event.target.value)}
          />
        </div>
        {identity && <Button size="sm" variant="ghost" onClick={() => { setActiveCell(null); setDescending(!descending); }}>Sort sample {descending ? '↓' : '↑'}</Button>}
        {filter && <span className="text-xs text-ink-muted">{visibleRows.length} visible</span>}
        <Button className="ml-auto" size="sm" variant="ghost" disabled={!canFillDown} onClick={() => setFillOpen(true)}><ArrowDown aria-hidden="true" size={14} /> Fill down</Button>
      </div>

      <div ref={scrollRef} className="max-h-[clamp(16rem,53dvh,38rem)] overflow-auto rounded-xl border border-border-hairline bg-surface" role="region" aria-label="Virtual sample sheet" tabIndex={0}>
        <table className="data-table relative block w-full" style={{ minWidth: `${5.5 + 10 * columns.length}rem` }}>
          <thead className="sticky top-0 z-20 block shadow-[0_1px_0_0_var(--hw-border)]">
            {table.getHeaderGroups().map((group) => (
              <tr key={group.id} className="flex w-full bg-surface-inset">
                {group.headers.map((header, index) => (
                  <th
                    key={header.id}
                    className={`flex h-auto min-h-10 items-center py-1.5 ${
                      index === 0
                        ? 'sticky left-0 z-30 w-12 flex-none justify-center bg-surface-inset'
                        : index === group.headers.length - 1
                          ? 'w-10 min-w-10 max-w-10 flex-none justify-center px-1'
                          : 'min-w-40 flex-1 !px-2'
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
              return (
                <tr
                  key={row.id}
                  data-row-id={row.original.row_id}
                  className="absolute top-0 left-0 flex w-full border-b border-border-hairline last:border-b-0 hover:bg-surface-inset/60"
                  style={{ transform: `translateY(${virtualRow.start}px)`, height: `${virtualRow.size}px` }}
                >
                  {cells.map((cell, index) => (
                    <td
                      key={cell.id}
                      className={`!h-full !border-b-0 flex items-center ${cellLayoutClass(index, cells.length, 'z-[5] bg-surface')}`}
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
            <p className="m-0 font-medium text-ink">{filter ? 'No matching records.' : 'No records yet.'}</p>
            <p className="m-0 text-xs">{filter ? 'Change or clear the filter.' : 'Add a row or import a tab-separated table to begin.'}</p>
          </div>
        )}
      </div>

      <Dialog open={fillOpen} onOpenChange={setFillOpen}>
        <DialogContent>
          <DialogTitle>Fill down {activeColumn?.key ?? activeCell?.column}</DialogTitle>
          <DialogDescription className="mt-2 text-sm text-ink-muted">
            Apply the active cell value <code className="metric-chip">{activeValue === '' ? '<"">' : activeValue}</code> to{' '}
            <strong className="metric text-ink">{visibleRows.length}</strong> visible record(s). This replaces the entire visible column and can invalidate pairing confirmation.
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
