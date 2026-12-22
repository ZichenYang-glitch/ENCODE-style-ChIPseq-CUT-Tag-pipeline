import {
  flexRender,
  getCoreRowModel,
  useReactTable,
  type CellContext,
  type ColumnDef,
  type HeaderContext,
} from '@tanstack/react-table';
import { useVirtualizer } from '@tanstack/react-virtual';
import { ArrowDown, Plus, Search, Tags, Trash2, Upload } from 'lucide-react';
import { useCallback, useEffect, useId, useMemo, useRef, useState, type ClipboardEvent, type KeyboardEvent, type RefObject } from 'react';
import type { SampleColumn } from '../../../contracts/schemaContract';
import type { DraftSampleRow } from '../../../contracts/types';
import { Button } from '../../../components/ui/button';
import { Dialog, DialogContent, DialogDescription, DialogTitle } from '../../../components/ui/dialog';
import { StatusGlyph } from '../../../components/scientific/StatusPill';
import { ReferenceList, type ReferenceSource } from '../../packs/CompatibleReferences';
import { EditSelected } from './EditSelected';
import type { DetailScope } from './SampleDetails';
import { recordSummary, sampleIdentity } from './recordSummary';

export interface SampleCellEdit { row_id: string; column: string; value: string }
export interface SampleFocusTarget { row_id: string; column: string; nonce: number }
export interface SampleCellIssue {
  severity: 'error' | 'warning';
  message: string;
  code: string;
  hint?: string | null;
  details?: string | null;
}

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
  const issueText = issue ? [issue.message, issue.hint].filter(Boolean).join(' ') : undefined;
  const isNumeric = sampleColumn.kind !== 'string';

  return (
    <div className="relative flex h-full w-full items-center">
      <input
        className={`h-full w-full min-w-0 border-0 px-2 font-mono text-xs text-ink outline-none transition-colors placeholder:italic placeholder:text-ink-muted/80 focus:bg-surface-selected focus:ring-2 focus:ring-inset focus:ring-focus-ring ${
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
        title={issueText ?? sampleColumn.description ?? value}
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
          title={issueText}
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

function ReferencePicker({ source, record, trigger, onChoose }: {
  source: ReferenceSource;
  record: number;
  trigger: RefObject<HTMLButtonElement>;
  onChoose: (revision: string) => void;
}) {
  const [open, setOpen] = useState(false);
  const id = useId();
  function close() {
    setOpen(false);
    trigger.current?.focus();
  }
  function dismiss(event: KeyboardEvent) {
    if (event.nativeEvent.isComposing) return;
    if (open && event.key === 'Escape') { event.preventDefault(); close(); }
  }
  return (
    <>
      <Button ref={trigger} type="button" size="sm" aria-expanded={open} aria-controls={open ? id : undefined}
        aria-keyshortcuts="Alt+ArrowDown" title="Choose reference (Alt + ↓)" onClick={() => setOpen(!open)} onKeyDown={dismiss}>
        Choose reference
      </Button>
      {open && (
        <section id={id} aria-label={`Reference for record ${record}`} onKeyDown={dismiss}
          className="min-w-0 basis-full rounded-xl border border-border-hairline p-3 text-[13px]">
          <div className="flex flex-wrap items-center justify-between gap-2">
            <h3 className="m-0 text-sm font-medium">Reference for record {record}</h3>
            <Button type="button" size="sm" variant="ghost" onClick={close}>Cancel</Button>
          </div>
          <ReferenceList workflow={source} onChoose={revision => { close(); onChoose(revision); }} />
        </section>
      )}
    </>
  );
}

export function SampleTable({
  rows,
  columns,
  referenceSource,
  description,
  summary,
  maxRows,
  onReuse,
  onImport,
  onDetails,
  onEdit,
  onAdd,
  onRemove,
  onFillDown,
  focusTarget,
  onFocusHandled,
  cellIssues,
  showGuidance = true,
}: {
  rows: DraftSampleRow[];
  columns: SampleColumn[];
  referenceSource?: ReferenceSource;
  description?: string;
  summary?: string;
  maxRows?: number;
  onReuse?: () => void;
  onImport?: () => void;
  onDetails?: (scope: DetailScope) => void;
  onEdit: (edit: SampleCellEdit) => void;
  onAdd: () => void;
  onRemove: (rowIds: string[]) => void;
  onFillDown: (rowIds: string[], column: string, value: string) => void;
  focusTarget?: SampleFocusTarget | null;
  onFocusHandled?: () => void;
  cellIssues?: Map<string, SampleCellIssue>;
  showGuidance?: boolean;
}) {
  const [filter, setFilter] = useState('');
  const [descending, setDescending] = useState(false);
  const [activeCell, setActiveCell] = useState<ActiveSampleCell | null>(null);
  const [fillScope, setFillScope] = useState<'visible' | 'selected' | null>(null);
  const [selected, setSelected] = useState(() => new Set<string>());
  const scrollRef = useRef<HTMLDivElement>(null);
  const referenceTrigger = useRef<HTMLButtonElement>(null);

  const identity = sampleIdentity(columns);
  const showNames = rows.some(row => row.annotations?.display_name);
  const recordNumbers = useMemo(() => new Map(rows.map((row, index) => [row.row_id, index + 1])), [rows]);
  const visibleRows = useMemo(() => {
    const query = filter.toLowerCase();
    const filtered = rows.filter((row) =>
      !query || Object.values(row.cells).some((value) => value.toLowerCase().includes(query)) ||
        Object.values(row.annotations ?? {}).some(value => value.toLowerCase().includes(query)),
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

  // Selection follows records across sorting and virtualization. Drop filtered or removed IDs permanently.
  const selectedIds = useMemo(
    () => visibleRows.filter(row => selected.has(row.row_id)).map(row => row.row_id),
    [visibleRows, selected],
  );
  useEffect(() => {
    if (selectedIds.length !== selected.size) {
      setSelected(new Set(selectedIds));
      setFillScope(null);
    }
  }, [selectedIds, selected.size]);

  const selectable = columns.some(column => !column.readOnly);
  function selectionBox(rowId?: string) {
    if (!selectable) return null;
    const all = rowId === undefined;
    const label = all ? `Select all ${visibleRows.length} visible records for editing` : `Select record ${recordNumbers.get(rowId)} for editing`;
    return (
      <label className="flex size-7 shrink-0 cursor-pointer items-center justify-center" title={label}>
        <input type="checkbox" className="size-4 appearance-auto p-0 accent-accent before:hidden max-sm:size-5"
          aria-label={label} disabled={!visibleRows.length}
          checked={all ? selectedIds.length > 0 && selectedIds.length === visibleRows.length : selected.has(rowId)}
          ref={node => { if (node && all) node.indeterminate = selectedIds.length > 0 && selectedIds.length < visibleRows.length; }}
          onChange={event => {
            const checked = event.target.checked;
            if (all) return setSelected(new Set(checked ? visibleRows.map(row => row.row_id) : []));
            const next = new Set(selected);
            if (checked) next.add(rowId);
            else next.delete(rowId);
            setSelected(next);
          }}
        />
      </label>
    );
  }

  const activeRow = useMemo(
    () => (activeCell ? rows.find((row) => row.row_id === activeCell.row_id) ?? null : null),
    [activeCell, rows],
  );
  const activeColumn = useMemo(
    () => (activeCell ? columns.find((column) => column.key === activeCell.column) ?? null : null),
    [activeCell, columns],
  );
  const activeValue = activeRow && activeColumn ? (activeRow.cells[activeColumn.key] ?? '') : '';
  const canEdit = Boolean(activeRow && activeColumn && !activeColumn.readOnly && visibleRows.includes(activeRow));
  const changingCell = focusTarget && (focusTarget.row_id !== activeRow?.row_id || focusTarget.column !== activeColumn?.key);

  const activeIssue = activeRow && activeColumn ? cellIssues?.get(`${activeRow.row_id}:${activeColumn.key}`) : undefined;
  const showActiveGuidance = Boolean(
    showGuidance &&
    canEdit &&
    activeRow &&
    activeColumn &&
    (activeIssue || activeColumn.enumValues?.length || (activeColumn.key === 'reference_id' && referenceSource)),
  );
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
    if (event.nativeEvent.isComposing) return;
    if (event.altKey && event.key === 'ArrowDown' && referenceTrigger.current) {
      event.preventDefault();
      referenceTrigger.current.focus();
      if (!event.repeat) referenceTrigger.current.click();
      return;
    }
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
    ...(showNames ? [{
      id: '$display_name',
      header: 'Display name',
      cell: ({ row }: CellContext<DraftSampleRow, unknown>) => (
        <span className="truncate whitespace-pre px-2 font-medium" title={row.original.annotations?.display_name}>
          {row.original.annotations?.display_name}
        </span>
      ),
    }] : []),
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
  ], [columns, showNames]);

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

  const minColumnRem = columns.length <= 2 ? 6 : 10;
  const cellLayout = (index: number, header = false) => {
    const edge = header ? 'bg-surface-inset' : 'bg-surface';
    if (index === 0) return `sticky left-0 z-10 w-[4.5rem] flex-none justify-start !px-1 ${edge}`;
    if (index === tableColumns.length - 1) return `sticky right-0 z-10 w-10 flex-none justify-center !px-1 ${edge}`;
    return `min-w-0 flex-1 ${header ? '!px-2' : '!p-0'}`;
  };

  return (
    <section className="min-w-0">
      <div className="mb-3 flex flex-wrap items-center justify-between gap-3">
        <div className="min-w-0 break-words">
          <h2 className="m-0 text-xl font-medium tracking-tight tnum">{summary ?? recordSummary(rows, identity).text}</h2>
          {description && <p className="mb-0 mt-1 text-sm text-ink-muted">{description}</p>}
          {issueCount > 0 && <p className="mb-0 mt-1 text-xs text-status-failed">{issueCount} flagged {issueCount === 1 ? 'cell' : 'cells'}</p>}
        </div>
        <div className="flex flex-wrap items-center gap-2">
          {onReuse && <Button size="sm" onClick={onReuse}><Search aria-hidden="true" size={14} /> Reuse samples</Button>}
          {onImport && <Button size="sm" onClick={onImport}><Upload aria-hidden="true" size={14} /> Import TSV</Button>}
          <Button size="sm" variant="primary" disabled={maxRows !== undefined && rows.length >= maxRows} onClick={onAdd}>
            <Plus aria-hidden="true" size={14} /> Add row
          </Button>
        </div>
      </div>
      <div className="mb-2 flex flex-wrap items-center gap-2">
        <div className="relative min-w-32 max-w-xs flex-1">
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
        {onDetails && rows.length > 0 && (
          <Button size="sm" variant="ghost" disabled={!visibleRows.length} onClick={() => onDetails({
            selected: selectedIds.length > 0,
            rowIds: selectedIds.length ? selectedIds : visibleRows.map(row => row.row_id),
          })}>
            <Tags aria-hidden="true" size={14} /> Sample details
          </Button>
        )}
        {selectedIds.length ? (
          <div className="ml-auto flex flex-wrap items-center gap-1">
            <Button size="sm" variant="ghost" onClick={() => setSelected(new Set())}>Clear selection</Button>
            <Button size="sm" variant="primary" onClick={() => setFillScope('selected')}>Edit selected</Button>
          </div>
        ) : (
          <Button className="ml-auto" size="sm" variant="ghost" disabled={!canEdit} onClick={() => setFillScope('visible')}>
            <ArrowDown aria-hidden="true" size={14} /> Fill down
          </Button>
        )}
        {referenceSource && !changingCell && canEdit && activeRow && activeColumn?.key === 'reference_id' && (
          <ReferencePicker
            key={JSON.stringify([referenceSource.workflow_id, referenceSource.version, activeRow.row_id])}
            source={referenceSource} record={recordNumbers.get(activeRow.row_id)!} trigger={referenceTrigger}
            onChoose={value => onEdit({ row_id: activeRow.row_id, column: activeColumn.key, value })}
          />
        )}
      </div>

      {selectable && rows.length > 0 && (
        <p role="status" className="mb-2 mt-0 text-xs text-ink-muted">
          <strong className="font-medium text-ink tnum">{selectedIds.length} of {visibleRows.length} selected for editing</strong>
          {' · '}All records stay in this run.
        </p>
      )}
      <div ref={scrollRef} className="max-h-[clamp(16rem,53dvh,38rem)] overflow-auto scroll-pl-[4.5rem] scroll-pr-10 rounded-xl border border-border-hairline bg-surface" role="region" aria-label="Virtual sample sheet" tabIndex={0}>
        <table className="data-table relative block w-full" style={{ minWidth: `${7 + minColumnRem * (tableColumns.length - 2)}rem` }}>
          <thead className="sticky top-0 z-20 block shadow-[0_1px_0_0_var(--hw-border)]">
            {table.getHeaderGroups().map((group) => (
              <tr key={group.id} className="flex w-full bg-surface-inset">
                {group.headers.map((header, index) => (
                  <th
                    key={header.id}
                    className={`flex h-auto min-h-10 items-center py-1.5 ${cellLayout(index, true)}`}
                  >
                    {index === 0 && selectionBox()}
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
                  aria-selected={selected.has(row.id)}
                  className="absolute top-0 left-0 flex w-full border-b border-border-hairline last:border-b-0 hover:bg-surface-inset/60 aria-selected:bg-surface-selected"
                  style={{ transform: `translateY(${virtualRow.start}px)`, height: `${virtualRow.size}px` }}
                >
                  {cells.map((cell, index) => (
                    <td
                      key={cell.id}
                      className={`!h-full !border-b-0 flex items-center ${cellLayout(index)}`}
                    >
                      {index === 0 && selectionBox(row.id)}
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
      {showActiveGuidance && activeRow && activeColumn && (
        <section aria-label="Active cell guidance" className="mt-2 rounded-xl border border-border-hairline bg-surface-inset/35 px-3 py-2 text-xs">
          <div className="flex flex-wrap items-center justify-between gap-2">
            <div className="min-w-0 [overflow-wrap:anywhere]">
              <span className="font-medium text-ink">
                Record {recordNumbers.get(activeRow.row_id)} · {activeColumn.label}
                {activeColumn.label !== activeColumn.key && ` (${activeColumn.key})`}
              </span>
              {activeIssue && (
                <span className={activeIssue.severity === 'error' ? 'ml-2 text-status-failed' : 'ml-2 text-status-filtered'}>
                  {activeIssue.message}
                  {activeIssue.hint && ` ${activeIssue.hint}`}
                </span>
              )}
              {!activeIssue && activeColumn.key === 'reference_id' && referenceSource && (
                <span className="ml-2 text-ink-muted">
                  Click Choose reference (Alt + ↓) above to pick an authorized, available revision.
                </span>
              )}
              {!activeIssue && activeColumn.key === 'strandedness' && activeColumn.enumValues?.includes('auto') && (
                <span className="ml-2 text-ink-muted">
                  Select a declared option, or choose auto to let the pipeline infer strand direction.
                </span>
              )}
            </div>
          </div>
          {activeColumn.enumValues && activeColumn.enumValues.length > 0 && (
            <div className="mt-2 flex flex-wrap items-center gap-1.5">
              {activeColumn.enumValues.map((option) => (
                <Button
                  key={option}
                  type="button"
                  size="sm"
                  variant={activeValue === option ? 'primary' : 'secondary'}
                  aria-pressed={activeValue === option}
                  onClick={() => onEdit({ row_id: activeRow.row_id, column: activeColumn.key, value: option })}
                >
                  {activeColumn.key === 'strandedness' && option === 'auto' ? 'auto (auto-detect)' : option}
                </Button>
              ))}
            </div>
          )}
          {activeIssue?.details && (
            <details className="mt-1.5 text-[11px] text-ink-muted">
              <summary className="cursor-pointer select-none hover:text-ink">Technical details</summary>
              <code className="mt-0.5 block break-all rounded bg-surface px-1.5 py-0.5 font-mono text-[11px] text-ink-muted">
                {activeIssue.details}
              </code>
            </details>
          )}
        </section>
      )}

      {fillScope === 'selected' && selectedIds.length > 0 && (
        <EditSelected
          columns={columns.filter(column => !column.readOnly)}
          initialColumn={canEdit ? activeColumn?.key : undefined}
          rows={rows}
          records={selectedIds.map(id => recordNumbers.get(id)!)}
          onClose={() => setFillScope(null)}
          onApply={(column, value) => {
            onFillDown(selectedIds, column, value);
            setFillScope(null);
          }}
        />
      )}
      <Dialog open={fillScope === 'visible'} onOpenChange={() => setFillScope(null)}>
        <DialogContent>
          <DialogTitle>Fill down {activeColumn?.key ?? activeCell?.column}</DialogTitle>
          <DialogDescription className="mt-2 text-sm text-ink-muted">
            Apply the active cell value <code className="metric-chip">{activeValue === '' ? '<"">' : activeValue}</code> to{' '}
            <strong className="metric text-ink">{visibleRows.length}</strong> visible record(s). This replaces the entire visible column and can invalidate pairing confirmation.
          </DialogDescription>
          <div className="mt-4 flex justify-end gap-2">
            <Button onClick={() => setFillScope(null)}>Cancel</Button>
            <Button
              variant="primary"
              disabled={!canEdit}
              onClick={() => {
                if (activeRow && activeColumn && !activeColumn.readOnly) {
                  const liveValue = activeRow.cells[activeColumn.key] ?? '';
                  onFillDown(visibleRows.map((row) => row.row_id), activeColumn.key, liveValue);
                }
                setFillScope(null);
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
