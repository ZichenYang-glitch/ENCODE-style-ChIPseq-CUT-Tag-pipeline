import { describe, expect, it } from 'vitest';
import { readWorkbenchSchema } from '../../contracts/schemaContract';
import { createAuthoringSchemaFixture } from '../../contracts/test-fixtures';
import { createEmptySampleRow, parseSampleTsv } from './sampleTsv';

function contract() {
  const parsed = readWorkbenchSchema(createAuthoringSchemaFixture());
  if (!parsed.ok) throw new Error('fixture must be supported');
  return parsed.value;
}

describe('sample TSV', () => {
  it('accepts quoted fields, CRLF, empty R2 and stable row ids without numeric coercion', () => {
    expect(parseSampleTsv(
      'sample\tfastq_1\tlayout\tfastq_2\r\n001\t/data/S1.fastq.gz\tSE\t\r\n',
      contract(),
      () => 'row-1',
    )).toEqual({
      ok: true,
      rows: [{ row_id: 'row-1', cells: { sample: '001', fastq_1: '/data/S1.fastq.gz', layout: 'SE', fastq_2: '' } }],
    });
  });

  it('prefills immutable schema constants', () => {
    const fixture = createAuthoringSchemaFixture();
    const items = (fixture.sample_schema as { items: { properties: Record<string, unknown> } }).items;
    items.properties.platform = { type: 'string', const: 'ILLUMINA' };
    const parsed = readWorkbenchSchema(fixture);
    if (!parsed.ok) throw new Error('fixture must be supported');
    expect(createEmptySampleRow(parsed.value, () => 'row').cells.platform).toBe('ILLUMINA');
  });

  it.each([
    '', 'sample\tfastq_1\tlayout\n',
    'sample\tfastq_1\tlayout\tsample\nS1\t/a\tSE\tS2\n',
    'sample\tfastq_1\nS1\t/a\n',
    'sample\tfastq_1\tlayout\tunknown\nS1\t/a\tSE\tx\n',
    'sample\tfastq_1\tlayout\nS1\t/a\n',
  ])('rejects malformed TSV', (text) => {
    expect(parseSampleTsv(text, contract(), () => 'row').ok).toBe(false);
  });

  it('accepts 2,000 rows and rejects row 2,001', () => {
    const make = (count: number) => `sample\tfastq_1\tlayout\n${Array.from(
      { length: count }, (_, index) => `S${index}\t/a\tSE`,
    ).join('\n')}\n`;
    expect(parseSampleTsv(make(2_000), contract(), () => 'row').ok).toBe(true);
    expect(parseSampleTsv(make(2_001), contract(), () => 'row').ok).toBe(false);
  });
});
