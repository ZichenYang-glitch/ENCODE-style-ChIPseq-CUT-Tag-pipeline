import { describe, expect, it } from 'vitest';
import type { DraftSampleRow } from '../../contracts/types';
import { parseDetailTsv, previewDetails, validAnnotations } from './sampleDetails';

const rows: DraftSampleRow[] = [
  { row_id: 'row-b', cells: { sample: '001', file: 'bound-a' }, annotations: { batch_id: 'old', condition: 'keep' } },
  { row_id: 'row-a', cells: { sample: '1', file: 'bound-b' } },
];
const scope = new Set(rows.map(row => row.row_id));
const parse = (text: string) => parseDetailTsv(text, rows, 'sample', scope, 4096);

describe('sample details', () => {
  it('uses exact sample IDs in any order, permits repeated names and clears only explicit empty cells', () => {
    const result = parse('display_name\tsample_id\tbatch_id\r\n"Z""9"\t1\t0001\r\n"Z""9"\t001\t\r\n');
    if ('error' in result) throw new Error(result.error);
    const next = previewDetails(rows, result.edits);
    expect(next).toEqual({
      rows: [
        { ...rows[0], annotations: { condition: 'keep', display_name: 'Z"9' } },
        { ...rows[1], annotations: { display_name: 'Z"9', batch_id: '0001' } },
      ],
      changed: 2, cleared: 1, error: '',
    });
    expect(rows[0].annotations?.batch_id).toBe('old');
    expect(next.rows[0].cells).toBe(rows[0].cells);
    const clear = previewDetails(rows, new Map([['row-b', { batch_id: '', condition: '' }]]));
    expect(clear.rows[0]).not.toHaveProperty('annotations');
    expect(clear.rows[1]).toBe(rows[1]);
  });

  it.each([
    'sample_id\n001', 'sample\tdisplay_name\n001\tA', 'sample_id\t__proto__\n1\tA',
    'sample_id\tcondition\tcondition\n1\tA\tB', 'sample_id\tfile\n001\tother',
    'sample_id\tbatch_id\n1\tok\n001', 'sample_id\tbatch_id\n1\tok\n001\tB\textra',
    'sample_id\tbatch_id\n1\tok\n001\t"oops', 'sample_id\tbatch_id\n1\tok\n001\t"A\nB"',
    'sample_id\tbatch_id\n1\tok\n002\tx', 'sample_id\tbatch_id\n1\tok\n1\tother',
    'sample_id\tbatch_id\n1\tok\n\tB', 'sample_id\tbatch_id\n1\tok\n001\tB/v1',
  ])('rejects the entire invalid TSV %j', text => {
    expect(parse(text)).toEqual({ error: expect.any(String) });
  });

  it('bounds Unicode characters individually and TSV bytes before parsing', () => {
    const text = '🟢'.repeat(256);
    expect(validAnnotations({ display_name: text })).toBe(true);
    for (const value of [text + 'a', 'x\\b', 'x\u0007', 'x\u0080', 42, null]) {
      expect(validAnnotations({ display_name: value })).toBe(false);
    }
    expect(validAnnotations({ other: 'value' })).toBe(false);
    expect(parse(text.repeat(5))).toEqual({ error: expect.stringContaining('size limit') });
  });
});
