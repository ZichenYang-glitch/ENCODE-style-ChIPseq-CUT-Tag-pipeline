import { describe, expect, it, vi } from 'vitest';
import type { RJSFSchema } from '@rjsf/utils';
import { createPropertyCheck } from './cspSafeValidator';
import { createAuthoringSchemaFixture } from './test-fixtures';
import { createDefaultObject, readWorkbenchSchema, rjsfValidator } from './schemaContract';

describe('readWorkbenchSchema', () => {
  it('validates Draft 2020-12 schemas with the CSP-safe interpreter adapter', () => {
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

  it('preserves escaped literal hyphens without changing a literal backslash or the source', () => {
    const field = Object.freeze({ pattern: '^S\\-[0-9]+$' });
    const root = { properties: { sample: field } };
    expect(rjsfValidator.isValid(root, { sample: 'S-01' }, root)).toBe(true);
    expect(rjsfValidator.isValid(field, 'S01', root)).toBe(false);
    expect(rjsfValidator.rawValidation(root, { sample: 'S01' }).errors).toMatchObject([{ keyword: 'pattern' }]);
    expect(rjsfValidator.isValid({ pattern: '^S\\\\-$' }, 'S\\-', root)).toBe(true);
    expect(field.pattern).toBe('^S\\-[0-9]+$');
  });

  it('shares a cloned index only for the current batch of catalog properties', () => {
    const field = Object.freeze({ $ref: '#/$defs/code' });
    const rule = Object.freeze({ pattern: '^S\\-[0-9]+$' });
    const root = Object.freeze({ $defs: { code: rule }, properties: { name: field, count: { minimum: 2 } } });
    const clone = vi.spyOn(globalThis, 'structuredClone');
    try {
      const check = createPropertyCheck(root);
      expect(check('name', 'S-1')).toBe(true);
      expect(check('name', 'S1')).toBe(false);
      expect(check('count', 1)).toBe(false);
      expect(check('count', 2)).toBe(true);
      expect(clone).toHaveBeenCalledTimes(1);
      const other = createPropertyCheck({ ...root, $defs: { code: { pattern: '^T' } } });
      expect(other('name', 'S-1')).toBe(false);
      expect(other('name', 'T1')).toBe(true);
      expect(check('name', 'T1')).toBe(false);
      expect(rule.pattern).toBe('^S\\-[0-9]+$');
      expect(rjsfValidator.isValid({ ...field }, 'S-1', root)).toBe(true);
    } finally {
      clone.mockRestore();
    }
  });

  it('maps referenced required fields once, retaining escaped paths and immutable inputs', () => {
    const rule = Object.freeze({ $ref: '#/$defs/row' });
    const root: RJSFSchema = Object.freeze({
      $defs: { row: { type: 'object' as const, required: ['name', 'group'] } },
      properties: { 'a/b~c': rule },
    });
    const errors = rjsfValidator.rawValidation(root, { 'a/b~c': {} }).errors;
    expect(errors).toMatchObject([
      { keyword: 'required', instancePath: '/a~1b~0c', params: { missingProperty: 'name' } },
      { keyword: 'required', instancePath: '/a~1b~0c', params: { missingProperty: 'group' } },
    ]);
    expect(rjsfValidator.isValid({ ...rule }, { name: 'A', group: 'G' }, root)).toBe(true);
    expect(rjsfValidator.isValid({ ...rule }, {}, root)).toBe(false);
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

  it('reads declared x-helixweave-path-columns without renaming generic file columns and fails closed on invalid declarations', () => {
    const schema = createAuthoringSchemaFixture();
    schema.sample_schema = {
      $schema: 'https://json-schema.org/draft/2020-12/schema',
      type: 'array',
      minItems: 1,
      'x-helixweave-path-columns': ['input_file'],
      items: {
        type: 'object',
        additionalProperties: false,
        required: ['sample', 'input_file'],
        properties: {
          sample: { type: 'string' },
          input_file: { type: 'string', minLength: 1, pattern: '\\.tsv$' },
        },
      },
    };
    const result = readWorkbenchSchema(schema);
    expect(result.ok).toBe(true);
    if (!result.ok) return;
    expect(result.value.pathColumns).toEqual(['input_file']);
    expect(result.value.sampleColumns.find((col) => col.key === 'input_file')).toMatchObject({
      key: 'input_file',
      label: 'input_file',
      isPath: true,
    });
    expect(result.value.sampleColumns.find((col) => col.key === 'sample')?.isPath).toBeUndefined();

    for (const bad of [['missing'], ['input_file', 'input_file'], [123], 'input_file']) {
      const broken = structuredClone(schema);
      (broken.sample_schema as Record<string, unknown>)['x-helixweave-path-columns'] = bad;
      expect(readWorkbenchSchema(broken)).toMatchObject({ ok: false, code: 'AUTHORING_SCHEMA_UNSUPPORTED' });
    }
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

  it('evaluates multipleOf with exact decimal/integer arithmetic across large integer and fractional boundaries', () => {
    const intMultipleSchema: RJSFSchema = {
      $schema: 'https://json-schema.org/draft/2020-12/schema',
      type: 'object',
      required: ['count'],
      additionalProperties: false,
      properties: {
        count: { type: 'integer', multipleOf: 2 },
      },
    };
    const decimalMultipleSchema: RJSFSchema = {
      $schema: 'https://json-schema.org/draft/2020-12/schema',
      type: 'object',
      additionalProperties: false,
      properties: {
        step_tenth: { type: 'number', multipleOf: 0.1 },
        step_ten_thousandth: { type: 'number', multipleOf: 0.0001 },
        step_one_half: { type: 'number', multipleOf: 1.5 },
        step_tiny: { type: 'number', multipleOf: 1e-8 },
        step_three: { type: 'number', multipleOf: 3 },
      },
    };

    // Large integer boundary reported against Go jsonschema: 1000000000 valid, 1000000001 invalid.
    for (const validInt of [0, -2, 2, 1_000_000_000, -1_000_000_000, Number.MAX_SAFE_INTEGER - 1]) {
      expect(rjsfValidator.isValid(intMultipleSchema, { count: validInt }, intMultipleSchema)).toBe(true);
      expect(rjsfValidator.validateFormData({ count: validInt }, intMultipleSchema).errors).toHaveLength(0);
    }
    for (const invalidInt of [1, -1, 1_000_000_001, -1_000_000_001, Number.MAX_SAFE_INTEGER]) {
      expect(rjsfValidator.isValid(intMultipleSchema, { count: invalidInt }, intMultipleSchema)).toBe(false);
      const formResult = rjsfValidator.validateFormData({ count: invalidInt }, intMultipleSchema);
      expect(formResult.errors).toHaveLength(1);
      expect(formResult.errors[0].name).toBe('multipleOf');
      expect(formResult.errorSchema.count?.__errors?.length).toBeGreaterThan(0);
    }

    // Decimal & scientific-notation boundaries (no floating-point false positives or false negatives).
    expect(rjsfValidator.isValid(decimalMultipleSchema, {
      step_tenth: 0.3,
      step_ten_thousandth: 0.0075,
      step_one_half: -4.5,
      step_tiny: 1e-7,
      step_three: 3e20,
    }, decimalMultipleSchema)).toBe(true);
    expect(rjsfValidator.isValid(decimalMultipleSchema, { step_tenth: 100_000_000.1 }, decimalMultipleSchema)).toBe(true);

    expect(rjsfValidator.isValid(decimalMultipleSchema, { step_tenth: 0.3000000001 }, decimalMultipleSchema)).toBe(false);
    expect(rjsfValidator.isValid(decimalMultipleSchema, { step_tenth: 100_000_000.15 }, decimalMultipleSchema)).toBe(false);
    expect(rjsfValidator.isValid(decimalMultipleSchema, { step_ten_thousandth: 0.00751 }, decimalMultipleSchema)).toBe(false);
    expect(rjsfValidator.isValid(decimalMultipleSchema, { step_one_half: 4.55 }, decimalMultipleSchema)).toBe(false);
    expect(rjsfValidator.isValid(decimalMultipleSchema, { step_tiny: 1.5e-8 }, decimalMultipleSchema)).toBe(false);
    expect(rjsfValidator.isValid(decimalMultipleSchema, { step_three: 1e20 }, decimalMultipleSchema)).toBe(false);
  });
});
