import { describe, expect, it } from 'vitest';
import { buildDraftReview } from './draft';
import type { SampleColumn } from './schemaContract';

const columns: SampleColumn[] = [
  { key: 'sample', label: 'Sample', description: null, required: true, kind: 'string', enumValues: null, defaultValue: '', readOnly: false },
  { key: 'score', label: 'Score', description: null, required: false, kind: 'number', enumValues: null, defaultValue: '', readOnly: false },
  { key: 'fastq_2', label: 'R2', description: null, required: false, kind: 'string', enumValues: null, defaultValue: '', readOnly: false },
];

describe('buildDraftReview', () => {
  it('always sends an explicit validation mode and keeps editing values unchanged', () => {
    const rows = [{ row_id: 'client-only', cells: { sample: '001', score: '97.5', fastq_2: '' } }];
    const result = buildDraftReview({ z: 1, a: 'first' }, rows, {}, columns, 2_097_152, 4_096, 'issue_snapshot');
    expect(result.ok).toBe(true);
    if (!result.ok) return;
    expect(result.payload).toMatchObject({
      mode: 'issue_snapshot',
      samples: [{ sample: '001', score: 97.5, fastq_2: '' }],
    });
    expect(result.serialized).not.toContain('client-only');
    expect(rows[0].cells.score).toBe('97.5');
  });

  it('rejects non-JSON values and oversized UTF-8 payloads', () => {
    expect(buildDraftReview({ invalid: Number.POSITIVE_INFINITY }, [], {}, [], 100, 4_096))
      .toMatchObject({ ok: false, code: 'DRAFT_NOT_JSON_SAFE' });
    expect(buildDraftReview({ emoji: '😀' }, [], {}, [], 10, 4_096))
      .toMatchObject({ ok: false, code: 'DRAFT_TOO_LARGE' });
  });

  it('rejects invalid numeric cells before serialization', () => {
    expect(buildDraftReview({}, [
      { row_id: 'row', cells: { sample: 'S1', score: 'NaN', fastq_2: '' } },
    ], {}, columns, 2_097_152, 4_096)).toMatchObject({
      ok: false, code: 'DRAFT_SAMPLE_INVALID', issue: { row: 1, column: 'score', code: 'SAMPLE_CELL_INVALID' },
    });
  });

  it('identifies the record and distinguishes fractional integers from out-of-range numbers', () => {
    const review = (score: string) => buildDraftReview({}, [
      { row_id: 'a', cells: { score: '1' } }, { row_id: 'b', cells: { score } },
    ], {}, [{ ...columns[1], kind: 'integer' }], 2_097_152, 4_096);
    expect(review('0.5')).toMatchObject({ ok: false, message: 'Record 2 · Column score requires an integer.' });
    expect(review('9007199254740992')).toMatchObject({ ok: false, message: 'Record 2 · Column score is outside the safe numeric range.' });
    expect(review('0').ok).toBe(true);
  });
});
