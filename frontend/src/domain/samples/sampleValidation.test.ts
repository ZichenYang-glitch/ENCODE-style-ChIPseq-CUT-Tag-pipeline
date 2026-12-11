import { describe, expect, it } from 'vitest';
import { normalizeSampleRows, validateSampleRows } from './sampleValidation';
import type { SampleColumn } from '../../contracts/schemaContract';

const columns: SampleColumn[] = [
  { key: 'sample', label: 'Sample', description: null, required: true, kind: 'string', enumValues: null, defaultValue: '', readOnly: false },
  { key: 'score', label: 'Score', description: null, required: false, kind: 'number', enumValues: null, defaultValue: '', readOnly: false },
  { key: 'lane', label: 'Lane', description: null, required: false, kind: 'integer', enumValues: null, defaultValue: '', readOnly: false },
  { key: 'fastq_2', label: 'R2', description: null, required: false, kind: 'string', enumValues: null, defaultValue: '', readOnly: false },
];

describe('sample transport normalization', () => {
  it('preserves strings and SE empty strings while normalizing numeric copies', () => {
    expect(normalizeSampleRows([
      { row_id: 'stable-row', cells: { sample: '001', score: '97.5', lane: '2', fastq_2: '' } },
    ], columns, 4_096)).toEqual({
      ok: true,
      samples: [{ sample: '001', score: 97.5, lane: 2, fastq_2: '' }],
    });
  });

  it('omits only empty optional numeric cells', () => {
    expect(normalizeSampleRows([
      { row_id: 'row', cells: { sample: 'S1', score: '', lane: '', fastq_2: '' } },
    ], columns, 4_096)).toEqual({ ok: true, samples: [{ sample: 'S1', fastq_2: '' }] });
  });

  it.each(['true', 'NaN', 'Infinity', '001', '1.2'])('rejects invalid integer lexical value %s', (lane) => {
    expect(normalizeSampleRows([
      { row_id: 'row', cells: { sample: 'S1', score: '1', lane, fastq_2: '' } },
    ], columns, 4_096).ok).toBe(false);
  });

  it('rejects non-string editing values without echoing private input', () => {
    const result = validateSampleRows([{ sample: 'private\0value' }], ['sample'], 4_096);
    expect(result).toMatchObject({ code: 'SAMPLE_CELL_INVALID', row: 1, column: 'sample' });
    expect(result).not.toHaveProperty('value');
    expect(result?.message).not.toContain('private');
  });
});
