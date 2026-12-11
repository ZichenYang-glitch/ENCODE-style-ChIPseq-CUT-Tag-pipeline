import { describe, expect, it, vi } from 'vitest';
import type { RJSFSchema } from '@rjsf/utils';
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

  it('validates Draft 2020-12 schemas without invoking Function/eval (strict script-src CSP)', () => {
    const schema: RJSFSchema = {
      $schema: 'https://json-schema.org/draft/2020-12/schema',
      type: 'object',
      $defs: {
        positiveInt: { type: 'integer', minimum: 1, maximum: 64 },
      },
      required: ['threads', 'mode'],
      additionalProperties: false,
      properties: {
        threads: { $ref: '#/$defs/positiveInt', title: 'CPU Threads', default: 8 },
        mode: { type: 'string', enum: ['fast', 'strict'], default: 'fast' },
        enable_spikein: { type: 'boolean', default: false },
        spikein_scale: { type: 'number', minimum: 1 },
        sample_id: { type: 'string', pattern: '^[A-Za-z][A-Za-z0-9_-]*$' },
        tuple: { type: 'array', prefixItems: [{ type: 'string' }, { type: 'integer' }], items: false } as RJSFSchema,
      },
      if: { properties: { enable_spikein: { const: true } }, required: ['enable_spikein'] },
      then: { required: ['spikein_scale'] },
    };

    const functionSpy = vi.spyOn(globalThis, 'Function').mockImplementation(() => {
      throw new Error('CSP violation: dynamic Function constructor is forbidden');
    });
    try {
      const defaults = createDefaultObject(schema);
      expect(defaults).toMatchObject({ threads: 8, mode: 'fast', enable_spikein: false });
      expect(rjsfValidator.isValid(schema, { threads: 16, mode: 'strict', enable_spikein: true, spikein_scale: 1000, tuple: ['chr1', 42] }, schema)).toBe(true);
      expect(rjsfValidator.isValid(schema, { threads: 0, mode: 'strict' }, schema)).toBe(false);
      expect(rjsfValidator.isValid(schema, { threads: 8, mode: 'fast', enable_spikein: true }, schema)).toBe(false);
      expect(rjsfValidator.isValid(schema, { threads: 8, mode: 'fast', extra: 1 }, schema)).toBe(false);
      expect(rjsfValidator.isValid(schema, { threads: 8, mode: 'fast', tuple: ['chr1', 42, 'extra'] }, schema)).toBe(false);

      const formResult = rjsfValidator.validateFormData({ threads: 0, mode: 'fast', enable_spikein: true }, schema);
      expect(formResult.errors.length).toBeGreaterThanOrEqual(2);
      expect(formResult.errorSchema.threads?.__errors?.length).toBeGreaterThan(0);
      expect(formResult.errorSchema.spikein_scale?.__errors?.length).toBeGreaterThan(0);
      expect(functionSpy).not.toHaveBeenCalled();
    } finally {
      functionSpy.mockRestore();
    }
  });
});
