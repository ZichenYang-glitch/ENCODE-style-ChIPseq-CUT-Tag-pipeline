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

export function recordSummary(rows: DraftSampleRow[], identity: string | null, projection?: unknown) {
  const records = `${rows.length} record${rows.length === 1 ? '' : 's'}`;
  if (!identity || !rows.length) return records;
  const projected = new Map<string, string>();
  if (projection !== undefined) {
    if (!Array.isArray(projection) || projection.length !== rows.length) return records;
    for (const row of projection) {
      if (!isPlainObject(row) || typeof row.row_id !== 'string' || typeof row.sample_id !== 'string') return records;
      projected.set(row.row_id, row.sample_id);
    }
  }
  const samples = new Set<string>();
  for (const { row_id, cells } of rows) {
    const value = cells[identity];
    if (typeof value !== 'string' || !value.trim() || value.trim() !== value ||
        (projection !== undefined && projected.get(row_id) !== value)) return records;
    samples.add(value);
  }
  return `${samples.size} distinct sample${samples.size === 1 ? '' : 's'} · ${records}`;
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
