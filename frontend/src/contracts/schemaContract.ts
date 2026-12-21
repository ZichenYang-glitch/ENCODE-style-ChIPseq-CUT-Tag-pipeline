import { getDefaultFormState, retrieveSchema, type RJSFSchema, type ValidatorType } from '@rjsf/utils';
import { createCspSafeValidator } from './cspSafeValidator';
import { isJsonObject, isPlainObject } from './jsonSafety';
import { isSampleCellSafe, isSampleColumnNameSafe } from '../domain/samples/sampleValidation';
import type { JsonObject, WorkflowInputLimits, WorkflowSchemaResponse } from './types';

const SCHEMA_VERSION = /^[1-9]\d*\.(?:0|[1-9]\d*)\.(?:0|[1-9]\d*)$/;
export const SUPPORTED_SCHEMA_DIALECT = 'https://json-schema.org/draft/2020-12/schema';
export const PLATFORM_AUTHORING_LIMITS: WorkflowInputLimits = {
  max_request_bytes: 2_097_152,
  max_sample_rows: 2_000,
  max_sample_columns: 64,
  max_sample_column_name_length: 128,
  max_sample_cell_length: 4_096,
};

// Zero-eval pure-interpreted Draft 2020-12 validator for strict CSP `script-src 'self'`.
// eslint-disable-next-line @typescript-eslint/no-explicit-any
export const rjsfValidator: ValidatorType<any, RJSFSchema, any> = createCspSafeValidator<any, RJSFSchema, any>();

export interface SampleColumn {
  key: string;
  label: string;
  description: string | null;
  required: boolean;
  kind: 'string' | 'number' | 'integer';
  enumValues: string[] | null;
  defaultValue: string;
  readOnly: boolean;
  isPath?: boolean;
}

export interface WorkbenchSchema {
  contract: WorkflowSchemaResponse;
  configSchema: RJSFSchema;
  sampleSchema: RJSFSchema;
  optionSchema: RJSFSchema;
  sampleColumns: SampleColumn[];
  pathColumns: string[];
  limits: WorkflowInputLimits;
}

export type WorkbenchSchemaResult =
  | { ok: true; value: WorkbenchSchema }
  | { ok: false; code: 'AUTHORING_SCHEMA_UNSUPPORTED'; message: string };

function unsupported(): WorkbenchSchemaResult {
  return {
    ok: false,
    code: 'AUTHORING_SCHEMA_UNSUPPORTED',
    message: 'This workflow authoring contract is not supported by this client.',
  };
}

function hasSupportedLimits(limits: WorkflowInputLimits): boolean {
  return Object.entries(PLATFORM_AUTHORING_LIMITS).every(([key, ceiling]) => {
    const advertised = limits[key as keyof WorkflowInputLimits];
    return Number.isInteger(advertised) && advertised > 0 && advertised <= ceiling;
  });
}

function hasOnlyLocalReferences(value: unknown, seen = new Set<object>()): boolean {
  if (value === null || typeof value !== 'object' || seen.has(value)) return true;
  seen.add(value);
  if (Array.isArray(value)) return value.every((item) => hasOnlyLocalReferences(item, seen));
  if (!isPlainObject(value)) return false;
  if ('$ref' in value && (typeof value.$ref !== 'string' || !value.$ref.startsWith('#/'))) {
    return false;
  }
  return Object.values(value).every((item) => hasOnlyLocalReferences(item, seen));
}

function asObjectSchema(value: unknown): RJSFSchema | null {
  if (!isPlainObject(value) || value.type !== 'object' || value.$schema !== SUPPORTED_SCHEMA_DIALECT) {
    return null;
  }
  return hasOnlyLocalReferences(value) ? value as RJSFSchema : null;
}

function sampleSchemaParts(value: unknown): {
  schema: RJSFSchema;
  properties: Record<string, unknown>;
  required: Set<string>;
} | null {
  if (!isPlainObject(value) || value.type !== 'array' || value.$schema !== SUPPORTED_SCHEMA_DIALECT) {
    return null;
  }
  if (!isPlainObject(value.items) || value.items.type !== 'object' ||
      !isPlainObject(value.items.properties) || value.items.additionalProperties !== false ||
      !hasOnlyLocalReferences(value)) return null;
  const requiredValues = value.items.required;
  if (requiredValues !== undefined && (!Array.isArray(requiredValues) ||
      !requiredValues.every((item) => typeof item === 'string'))) return null;
  const propertyKeys = new Set(Object.keys(value.items.properties));
  if ((requiredValues ?? []).some((item) => !propertyKeys.has(item as string))) return null;
  return {
    schema: value as RJSFSchema,
    properties: value.items.properties,
    required: new Set((requiredValues ?? []) as string[]),
  };
}

function readSampleColumns(
  properties: Record<string, unknown>,
  required: Set<string>,
  limits: WorkflowInputLimits,
): SampleColumn[] | null {
  if (Object.keys(properties).length > limits.max_sample_columns) return null;
  const columns: SampleColumn[] = [];
  for (const [key, definition] of Object.entries(properties)) {
    if (!isSampleColumnNameSafe(key, limits.max_sample_column_name_length) ||
        !isPlainObject(definition) ||
        !['string', 'number', 'integer'].includes(String(definition.type))) return null;
    const kind = definition.type as SampleColumn['kind'];
    const scalarText = (value: unknown): string | null => {
      if (typeof value === 'string') return isSampleCellSafe(value, limits.max_sample_cell_length) ? value : null;
      if (kind !== 'string' && typeof value === 'number' && Number.isFinite(value) &&
          (!Number.isInteger(value) || Number.isSafeInteger(value))) return String(value);
      return null;
    };
    const rawEnum = definition.enum;
    const enumValues = rawEnum === undefined ? null : Array.isArray(rawEnum)
      ? rawEnum.map(scalarText)
      : null;
    if (rawEnum !== undefined && (enumValues === null || enumValues.some((value) => value === null))) return null;
    const constValue = definition.const === undefined ? null : scalarText(definition.const);
    const declaredDefault = definition.default === undefined ? null : scalarText(definition.default);
    if ((definition.const !== undefined && constValue === null) ||
        (definition.default !== undefined && declaredDefault === null)) return null;
    const normalizedEnum = enumValues as string[] | null;
    if (constValue !== null && normalizedEnum !== null && !normalizedEnum.includes(constValue)) return null;
    const allowedValues = constValue !== null ? [constValue] : normalizedEnum;
    const defaultValue = constValue ?? declaredDefault ?? '';
    if (allowedValues !== null && defaultValue && !allowedValues.includes(defaultValue)) return null;
    columns.push({
      key,
      label: typeof definition.title === 'string' ? definition.title : key,
      description: typeof definition.description === 'string' ? definition.description : null,
      required: required.has(key),
      kind,
      enumValues: allowedValues,
      defaultValue,
      readOnly: definition.const !== undefined,
    });
  }
  return columns.length > 0 ? columns : null;
}

function readPathColumns(
  sampleSchema: RJSFSchema,
  columns: SampleColumn[],
): string[] | null {
  const declared = (sampleSchema as Record<string, unknown>)['x-helixweave-path-columns'];
  if (declared === undefined) {
    return columns.filter((column) => column.key === 'fastq_1' || column.key === 'fastq_2').map((column) => column.key);
  }
  if (!Array.isArray(declared) || !declared.every((item): item is string => typeof item === 'string')) {
    return null;
  }
  const byKey = new Map(columns.map((column) => [column.key, column]));
  const seen = new Set<string>();
  for (const key of declared) {
    const column = byKey.get(key);
    if (!column || column.kind !== 'string' || seen.has(key)) return null;
    seen.add(key);
  }
  return [...declared];
}

export function readWorkbenchSchema(contract: WorkflowSchemaResponse): WorkbenchSchemaResult {
  const modes = contract.authoring_modes;
  const inputs = contract.input_modes;
  if (!SCHEMA_VERSION.test(contract.schema_version) ||
      contract.schema_dialect !== SUPPORTED_SCHEMA_DIALECT ||
      !modes.config.includes('schema_form') || !modes.config.includes('yaml') ||
      !modes.samples.includes('tsv_upload') || !modes.samples.includes('inline_table') ||
      !modes.options.includes('schema_form') || !inputs.config.includes('object') ||
      !inputs.samples.includes('inline_rows') || !inputs.options.includes('object') ||
      !hasSupportedLimits(contract.limits)) return unsupported();
  const configSchema = asObjectSchema(contract.config_schema);
  const optionSchema = asObjectSchema(contract.option_schema);
  const sampleParts = sampleSchemaParts(contract.sample_schema);
  if (!configSchema || !optionSchema || !sampleParts) return unsupported();
  const rawColumns = readSampleColumns(sampleParts.properties, sampleParts.required, contract.limits);
  if (!rawColumns) return unsupported();
  const pathColumns = readPathColumns(sampleParts.schema, rawColumns);
  if (!pathColumns) return unsupported();
  const pathSet = new Set(pathColumns);
  const sampleColumns = rawColumns.map((column) => (pathSet.has(column.key) ? { ...column, isPath: true } : column));
  try {
    createDefaultObject(configSchema);
    createDefaultObject(optionSchema);
    rjsfValidator.isValid(sampleParts.schema, [], sampleParts.schema);
  } catch {
    return unsupported();
  }
  return {
    ok: true,
    value: {
      contract,
      configSchema,
      sampleSchema: sampleParts.schema,
      optionSchema,
      sampleColumns,
      pathColumns,
      limits: contract.limits,
    },
  };
}

export function createDefaultObject(schema: RJSFSchema): JsonObject {
  const defaults = getDefaultFormState(rjsfValidator, schema, undefined, schema);
  if (defaults === undefined) return {};
  if (!isJsonObject(defaults)) throw new Error('Schema defaults must produce one JSON object.');
  return defaults;
}

// Pack overrides wrap the upstream field in allOf. Resolve its metadata the
// same way as the form, but validate values against the original constraints.
export function parameterDetails(schema: RJSFSchema, name: string) {
  const field = Object.prototype.hasOwnProperty.call(schema.properties ?? {}, name) && schema.properties?.[name];
  if (!isPlainObject(field)) return;
  const details = field.allOf || field.$ref ? retrieveSchema(rjsfValidator, field, schema) : field;
  if (details.default !== undefined && !rjsfValidator.isValid(field, details.default, schema)) {
    return { ...details, default: undefined };
  }
  return details;
}
