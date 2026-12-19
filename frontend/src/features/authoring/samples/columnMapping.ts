import Papa from 'papaparse';
import type { WorkbenchSchema } from '../../../contracts/schemaContract';
import { parseSampleTsv, type SampleTsvResult } from '../../../domain/samples/sampleTsv';

export interface ColumnMapping {
  headers: string[];
  rows: string[][];
  // Empty means undecided. Only an explicit Ignore choice sets null.
  targets: (string | null)[];
}

function invalid(message: string, row: number | null = null): SampleTsvResult {
  return { ok: false, issue: { code: 'SAMPLE_TSV_INVALID', message, row, column: null } };
}

export function readImport(text: string, schema: WorkbenchSchema): SampleTsvResult | ColumnMapping {
  const parsed = parseSampleTsv(text, schema);
  // Only an unknown or missing header has a field on line one. Keep the
  // original parser's syntax, size, duplicate-header and data errors intact.
  if (parsed.ok || parsed.issue.row !== 1 || !parsed.issue.column) return parsed;

  const { data } = Papa.parse<string[]>(text, { delimiter: '\t', dynamicTyping: false, skipEmptyLines: false });
  const [headers, ...rows] = data;
  const blank = (row: string[]) => row.length === 1 && row[0] === '';
  while (rows.length && blank(rows[rows.length - 1])) rows.pop();
  if (rows.length > schema.limits.max_sample_rows) {
    return invalid(`This workflow accepts up to ${schema.limits.max_sample_rows} records.`);
  }
  // Check the entire source before projecting, including columns that may
  // be ignored. Otherwise an extra cell can silently shift a sample ID.
  const badRow = rows.findIndex(row => blank(row) || row.length !== headers.length);
  if (badRow !== -1) return invalid('Match the number of cells to the TSV header.', badRow + 2);

  const keys = new Set(schema.sampleColumns.map(column => column.key));
  return { headers, rows, targets: headers.map(header => keys.has(header) ? header : '') };
}

export function mapImport({ rows, targets }: ColumnMapping, schema: WorkbenchSchema): SampleTsvResult {
  const kept = targets.flatMap((key, index) => key ? [{ key, index }] : []);
  const keys = kept.map(column => column.key);
  if (new Set(keys).size !== keys.length) return invalid('Choose a different workflow field for each column.');
  const missing = schema.sampleColumns.filter(column => column.required && !keys.includes(column.key)).map(column => column.key);
  if (missing.length) {
    const hint = targets.includes('') ? 'Match columns not declared by this workflow.' : 'The table is missing a required field.';
    return invalid(`${hint} Map or add ${missing.join(', ')}.`);
  }
  if (targets.includes('')) return invalid('Use each field once. Match or ignore the remaining columns.');
  if (!keys.length) return invalid('Map at least one TSV column to a workflow field.');

  const projected = rows.map(row => kept.map(({ index }) => row[index]));
  const text = Papa.unparse([keys, ...projected], { delimiter: '\t', newline: '\n' });
  const result = parseSampleTsv(text, schema);
  // A trailing row with only ignored values may now look like an empty line.
  if (result.ok && result.rows.length !== rows.length) return invalid('Check for empty records after mapping.');
  return result;
}
