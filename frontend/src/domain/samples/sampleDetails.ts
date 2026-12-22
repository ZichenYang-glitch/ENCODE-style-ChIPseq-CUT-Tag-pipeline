import Papa from 'papaparse';
import { isPlainObject } from '../../contracts/jsonSafety';
import type { DraftSampleRow, SampleAnnotations } from '../../contracts/types';
import { codePointLength } from './sampleValidation';

export const detailLabels = {
  display_name: 'Display name',
  source_id: 'Source ID',
  batch_id: 'Batch ID',
  cell_type: 'Cell type',
  experiment_type: 'Experiment type',
  condition: 'Condition',
} satisfies Record<keyof SampleAnnotations, string>;

export type DetailKey = keyof SampleAnnotations;
export const detailKeys = Object.keys(detailLabels) as DetailKey[];
export type DetailEdits = Map<string, SampleAnnotations>;

export function validDetail(value: unknown): value is string {
  return typeof value === 'string' && !/[/\\\p{Cc}\p{Cs}]/u.test(value) && codePointLength(value) <= 256;
}

export function validAnnotations(value: unknown): value is SampleAnnotations {
  return isPlainObject(value) && Object.entries(value).every(([key, text]) =>
    Object.prototype.hasOwnProperty.call(detailLabels, key) && validDetail(text));
}

export const detailLimit = 'Use up to 256 characters without slashes or control characters.';

export function parseDetailTsv(
  text: string, rows: DraftSampleRow[], identity: string, scope: ReadonlySet<string>, maxBytes: number,
): { edits: DetailEdits } | { error: string } {
  if (new TextEncoder().encode(text).byteLength > maxBytes) return { error: 'The TSV exceeds the draft size limit.' };
  const { data, errors } = Papa.parse<string[]>(text, { delimiter: '\t', dynamicTyping: false, skipEmptyLines: false });
  if (errors.length) return { error: 'Check the quotes and tabs in the TSV.' };
  const [headers, ...records] = data;
  while (records.at(-1)?.length === 1 && records.at(-1)?.[0] === '') records.pop();
  const idIndex = headers?.indexOf('sample_id') ?? -1;
  if (idIndex < 0 || headers.length < 2 || !records.length) {
    return { error: 'Include sample_id, at least one detail column and a data row.' };
  }
  if (new Set(headers).size !== headers.length) return { error: 'Use each column only once.' };
  if (headers.some(key => key !== 'sample_id' && !Object.prototype.hasOwnProperty.call(detailLabels, key))) {
    return { error: 'Use only sample_id and the detail columns shown above.' };
  }

  // Uniqueness is a property of the whole draft, even if a filter hides a second lane.
  const bySample = new Map<string, string | null>();
  for (const row of rows) {
    const id = row.cells[identity];
    if (id) bySample.set(id, bySample.has(id) ? null : row.row_id);
  }
  const edits: DetailEdits = new Map();
  for (const [index, fields] of records.entries()) {
    const line = 'TSV row ' + (index + 2) + ' · ';
    if (fields.length !== headers.length) return { error: line + 'Match the number of cells to the header.' };
    const id = fields[idIndex];
    const rowId = bySample.get(id);
    if (!id.trim() || rowId === undefined) return { error: line + 'Enter an existing sample ID exactly as shown.' };
    if (rowId === null) return { error: line + 'This ID matches multiple records. Edit each record directly.' };
    if (!scope.has(rowId)) return { error: line + 'This record is outside the current selection or filter.' };
    if (edits.has(rowId)) return { error: line + 'This sample ID appears twice in the TSV.' };
    const values: SampleAnnotations = {};
    for (const [column, value] of fields.entries()) {
      if (column === idIndex) continue;
      const key = headers[column] as DetailKey;
      if (!validDetail(value)) return { error: line + detailLabels[key] + ' · ' + detailLimit };
      values[key] = value;
    }
    edits.set(rowId, values);
  }
  return { edits };
}

// Blank cells clear only the explicitly edited fields. Keep the original row order and file bindings.
export function previewDetails(rows: DraftSampleRow[], edits: DetailEdits) {
  let changed = 0;
  let cleared = 0;
  let error = '';
  const next = rows.map((row, index) => {
    const patch = edits.get(row.row_id);
    if (!patch) return row;
    const annotations = { ...row.annotations };
    let modified = false;
    for (const key of detailKeys) {
      const value = patch[key];
      if (value === undefined || value === (annotations[key] ?? '')) continue;
      if (!error && !validDetail(value)) error = `Record ${index + 1} · ${detailLabels[key]} · ${detailLimit}`;
      if (value) annotations[key] = value;
      else { delete annotations[key]; cleared++; }
      modified = true;
    }
    if (!modified) return row;
    changed++;
    const updated = { ...row };
    if (Object.keys(annotations).length) updated.annotations = annotations;
    else delete updated.annotations;
    return updated;
  });
  return { rows: next, changed, cleared, error };
}
