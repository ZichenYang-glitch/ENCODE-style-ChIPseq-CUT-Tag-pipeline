import type { SampleColumn } from '../../contracts/schemaContract';
import type { DraftSampleRow, SampleTransportRow } from '../../contracts/types';

const FORBIDDEN_SAMPLE_TRANSPORT_CHARACTERS = /\0|\t|\r|\n/;
const JSON_NUMBER = /^-?(?:0|[1-9]\d*)(?:\.\d+)?(?:[eE][+-]?\d+)?$/;

export interface SampleTransportIssue {
  code: 'SAMPLE_CELL_INVALID' | 'SAMPLE_CELL_LIMIT_EXCEEDED';
  message: string;
  row: number;
  column: string;
}

export function codePointLength(value: string): number {
  return Array.from(value).length;
}

export function isSampleColumnNameSafe(value: string, maxLength: number): boolean {
  return value.length > 0 && codePointLength(value) <= maxLength &&
    !FORBIDDEN_SAMPLE_TRANSPORT_CHARACTERS.test(value);
}

function validateSampleCell(
  value: unknown,
  maxLength: number,
): Pick<SampleTransportIssue, 'code' | 'message'> | null {
  if (typeof value !== 'string') {
    return { code: 'SAMPLE_CELL_INVALID', message: 'Every edited sample cell must remain a string.' };
  }
  if (FORBIDDEN_SAMPLE_TRANSPORT_CHARACTERS.test(value)) {
    return {
      code: 'SAMPLE_CELL_INVALID',
      message: 'Sample cells cannot contain tabs, line breaks, or NUL characters.',
    };
  }
  if (codePointLength(value) > maxLength) {
    return {
      code: 'SAMPLE_CELL_LIMIT_EXCEEDED',
      message: 'A sample cell exceeds the workflow authoring limit.',
    };
  }
  return null;
}

export function isSampleCellSafe(value: unknown, maxLength: number): boolean {
  return validateSampleCell(value, maxLength) === null;
}

export function validateSampleRows(
  rows: readonly Readonly<Record<string, unknown>>[],
  columnOrder: readonly string[],
  maxCellLength: number,
  firstRowNumber = 1,
): SampleTransportIssue | null {
  for (const [rowIndex, row] of rows.entries()) {
    for (const column of columnOrder) {
      const value = Object.prototype.hasOwnProperty.call(row, column) ? row[column] : '';
      const issue = validateSampleCell(value, maxCellLength);
      if (issue !== null) return { ...issue, row: firstRowNumber + rowIndex, column };
    }
  }
  return null;
}

export type NormalizeSampleRowsResult =
  | { ok: true; samples: SampleTransportRow[] }
  | { ok: false; issue: SampleTransportIssue };

export function normalizeSampleRows(
  rows: readonly DraftSampleRow[],
  columns: readonly SampleColumn[],
  maxCellLength: number,
): NormalizeSampleRowsResult {
  const editingIssue = validateSampleRows(
    rows.map((row) => row.cells),
    columns.map((column) => column.key),
    maxCellLength,
  );
  if (editingIssue) return { ok: false, issue: editingIssue };
  const samples: SampleTransportRow[] = [];
  for (const [rowIndex, row] of rows.entries()) {
    const sample: SampleTransportRow = {};
    for (const column of columns) {
      const source = row.cells[column.key] ?? '';
      if (source === '' && column.kind !== 'string' && !column.required) continue;
      if (column.kind === 'string') {
        sample[column.key] = source;
        continue;
      }
      if (!JSON_NUMBER.test(source)) {
        return {
          ok: false,
          issue: {
            code: 'SAMPLE_CELL_INVALID',
            message: `Column ${column.key} requires a finite ${column.kind}.`,
            row: rowIndex + 1,
            column: column.key,
          },
        };
      }
      const value = Number(source);
      if (!Number.isFinite(value) || (column.kind === 'integer' && !Number.isSafeInteger(value)) ||
          (column.kind === 'number' && Number.isInteger(value) && !Number.isSafeInteger(value))) {
        return {
          ok: false,
          issue: {
            code: 'SAMPLE_CELL_INVALID',
            message: Number.isFinite(value) && !Number.isInteger(value)
              ? `Column ${column.key} requires an integer.`
              : `Column ${column.key} is outside the safe numeric range.`,
            row: rowIndex + 1,
            column: column.key,
          },
        };
      }
      sample[column.key] = value;
    }
    samples.push(sample);
  }
  return { ok: true, samples };
}
