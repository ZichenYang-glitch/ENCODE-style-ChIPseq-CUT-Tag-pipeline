import { isPlainObject } from '../../../contracts/jsonSafety';
import type { SampleColumn, WorkbenchSchema } from '../../../contracts/schemaContract';
import type { DraftSampleRow } from '../../../contracts/types';

// Only the two identity keys understood by WorkbenchRow.IntakeRow carry sample identity.
// Row IDs, read names, library IDs and display labels are never substitutes.
export function sampleIdentity(columns: SampleColumn[]) {
  const candidates = columns.filter(({ key }) => key === 'sample' || key === 'sample_id');
  return candidates.length === 1 && candidates[0].kind === 'string' ? candidates[0].key : null;
}

export function displayColumns(columns: SampleColumn[]) {
  const identity = sampleIdentity(columns);
  if (!identity || columns[0].key === identity) return columns;
  return [...columns.filter((column) => column.key === identity), ...columns.filter((column) => column.key !== identity)];
}

function sampleCounts(rows: DraftSampleRow[], identity: string | null, projection?: unknown) {
  if (!identity || !rows.length) return null;
  const projected = new Map<string, string>();
  if (projection !== undefined) {
    if (!Array.isArray(projection) || projection.length !== rows.length) return null;
    for (const row of projection) {
      if (!isPlainObject(row) || typeof row.row_id !== 'string' || typeof row.sample_id !== 'string') return null;
      projected.set(row.row_id, row.sample_id);
    }
  }
  const samples = new Map<string, number>();
  for (const { row_id, cells } of rows) {
    const value = cells[identity];
    if (typeof value !== 'string' || !value.trim() || value.trim() !== value ||
        (projection !== undefined && projected.get(row_id) !== value)) return null;
    samples.set(value, (samples.get(value) ?? 0) + 1);
  }
  return samples;
}

export function recordSummary(rows: DraftSampleRow[], identity: string | null, projection?: unknown) {
  const records = `${rows.length} record${rows.length === 1 ? '' : 's'}`;
  const samples = sampleCounts(rows, identity, projection);
  const text = samples ? `${samples.size} distinct sample${samples.size === 1 ? '' : 's'} · ${records}` : records;
  return { text, samples };
}

export function compareRecords(
  columns: SampleColumn[], current: DraftSampleRow[], incoming: DraftSampleRow[], samples: ReadonlyMap<string, number> | null,
) {
  const identity = sampleIdentity(columns);
  const next = sampleCounts(incoming, identity);
  // Decide uniqueness before consuming any matches. A remaining lane of a
  // repeated sample cannot be paired just because the other lanes matched.
  const matchKey = ({ cells }: DraftSampleRow) => {
    const id = identity && cells[identity];
    if (id && samples?.get(id) === 1 && next?.get(id) === 1) return 'id:' + id;
    return JSON.stringify(columns.map(({ key }) => cells[key] ?? ''));
  };
  const positions = new Map<string, number[]>();
  for (let i = current.length - 1; i >= 0; i--) {
    const key = matchKey(current[i]);
    if (!positions.has(key)) positions.set(key, []);
    positions.get(key)!.push(i);
  }
  const removed = new Set(current.map((_, i) => i + 1));
  const added: number[] = [];
  const edits: { record: number; line: number; fields: string[] }[] = [];
  let unchanged = 0;
  incoming.forEach((row, i) => {
    const previous = positions.get(matchKey(row))?.pop();
    if (previous === undefined) {
      added.push(i + 2);
      return;
    }
    removed.delete(previous + 1);
    const fields = columns.filter(({ key }) => (current[previous].cells[key] ?? '') !== (row.cells[key] ?? ''));
    if (!fields.length) unchanged++;
    else edits.push({ record: previous + 1, line: i + 2, fields: fields.map(field => field.key) });
  });
  const hasAmbiguousIds = samples?.size !== current.length || next?.size !== incoming.length;
  return { added, removed: [...removed], edits, unchanged, hasAmbiguousIds };
}

export function describeRecord({ sampleSchema, sampleColumns }: WorkbenchSchema) {
  const item = sampleSchema.items;
  if (isPlainObject(item)) {
    if (typeof item.description === 'string' && item.description.trim()) return item.description;
    if (typeof item.title === 'string' && item.title.trim()) return `One row per ${item.title}.`;
  }
  if (sampleSchema.description?.trim()) return sampleSchema.description;
  const fields = displayColumns(sampleColumns).filter((column) => column.required).map((column) => column.label);
  if (fields.length && fields.length <= 4) {
    const last = fields.pop();
    return `Each record requires ${fields.length ? `${fields.join(', ')} and ` : ''}${last}.`;
  }
  return 'Each row is one input record.';
}
