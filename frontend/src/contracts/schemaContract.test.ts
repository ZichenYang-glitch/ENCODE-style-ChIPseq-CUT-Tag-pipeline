import { describe, expect, it } from 'vitest';
import { createAuthoringSchemaFixture } from './test-fixtures';
import { createDefaultObject, readWorkbenchSchema, rjsfValidator } from './schemaContract';

describe('readWorkbenchSchema', () => {
  it('compiles Draft 2020-12 schemas with the explicit Ajv2020 adapter', () => {
    const result = readWorkbenchSchema(createAuthoringSchemaFixture());
    expect(result.ok).toBe(true);
    if (!result.ok) return;
    const config = createDefaultObject(result.value.configSchema);
    expect(config).toMatchObject({ outdir: 'results', threads: 8 });
    expect(rjsfValidator.isValid(result.value.configSchema, config, result.value.configSchema)).toBe(true);
    expect(rjsfValidator.isValid(result.value.sampleSchema, [
      { sample: 'S1', fastq_1: '/data/S1.fastq.gz', layout: 'SE' },
    ], result.value.sampleSchema)).toBe(true);
  });

  it('accepts string, number and integer sample declarations', () => {
    const schema = createAuthoringSchemaFixture();
    const items = (schema.sample_schema as { items: { properties: Record<string, unknown> } }).items;
    items.properties.fragment_length = { type: 'number', default: '97.5' };
    items.properties.lane = { type: 'integer', default: '001' };
    const result = readWorkbenchSchema(schema);
    expect(result.ok).toBe(true);
    if (!result.ok) return;
    expect(result.value.sampleColumns.slice(-2).map((column) => [column.kind, column.defaultValue])).toEqual([
      ['number', '97.5'],
      ['integer', '001'],
    ]);
  });

  it('accepts stricter positive limits and rejects zero, excess or non-integer limits', () => {
    const schema = createAuthoringSchemaFixture();
    schema.limits.max_sample_rows = 96;
    expect(readWorkbenchSchema(schema).ok).toBe(true);
    for (const value of [0, -1, 1.5, 2_001]) {
      schema.limits.max_sample_rows = value;
      expect(readWorkbenchSchema(schema).ok).toBe(false);
    }
  });

  it.each([
    ['Draft 7 dialect', (schema: ReturnType<typeof createAuthoringSchemaFixture>) => {
      Object.assign(schema, { schema_dialect: 'http://json-schema.org/draft-07/schema#' });
    }],
    ['remote reference', (schema: ReturnType<typeof createAuthoringSchemaFixture>) => {
      Object.assign(schema.config_schema as object, { $ref: 'https://example.test/private.json' });
    }],
    ['open sample properties', (schema: ReturnType<typeof createAuthoringSchemaFixture>) => {
      Object.assign((schema.sample_schema as { items: object }).items, { additionalProperties: true });
    }],
  ])('fails closed for %s', (_label, mutate) => {
    const schema = createAuthoringSchemaFixture();
    mutate(schema);
    expect(readWorkbenchSchema(schema)).toMatchObject({ ok: false, code: 'AUTHORING_SCHEMA_UNSUPPORTED' });
  });

  it('retains safe string constants as immutable values', () => {
    const schema = createAuthoringSchemaFixture();
    const items = (schema.sample_schema as { items: { properties: Record<string, unknown>; required: string[] } }).items;
    items.properties.platform = { type: 'string', const: 'ILLUMINA' };
    items.required.push('platform');
    const result = readWorkbenchSchema(schema);
    expect(result.ok).toBe(true);
    if (!result.ok) return;
    expect(result.value.sampleColumns.at(-1)).toMatchObject({
      enumValues: ['ILLUMINA'], defaultValue: 'ILLUMINA', readOnly: true,
    });
  });
});
