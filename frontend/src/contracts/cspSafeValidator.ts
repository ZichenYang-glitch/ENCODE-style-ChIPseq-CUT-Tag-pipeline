import { dereference, validate, type Schema } from '@cfworker/json-schema';
import {
  createErrorHandler,
  getDefaultFormState,
  getUiOptions,
  toErrorSchema,
  unwrapErrorHandler,
  validationDataMerge,
  type CustomValidator,
  type ErrorSchema,
  type ErrorTransformer,
  type FormContextType,
  type RJSFSchema,
  type RJSFValidationError,
  type StrictRJSFSchema,
  type UiSchema,
  type ValidationData,
  type ValidatorType,
} from '@rjsf/utils';
import { isPlainObject } from './jsonSafety';

export interface RawValidationError {
  keyword: string;
  instancePath: string;
  schemaPath: string;
  params: Record<string, unknown>;
  message: string;
  parentSchema?: Record<string, unknown>;
}

// JSON Schema uses Unicode regular expressions. Preserve literal hyphens from
// accepted Pack patterns, including inside classes, without changing escaped backslashes.
function index(schema: Schema) {
  const refs = dereference(schema);
  for (const rule of Object.values(refs)) {
    if (typeof rule === 'object' && rule.pattern?.includes('\\-')) {
      rule.pattern = rule.pattern.replace(/\\\\|\\-/g, escape => escape === '\\-' ? '\\x2d' : escape);
    }
  }
  return refs;
}

// The library indexes schemas in place. Keep the originals (including frozen
// schemas and detached RJSF fields) untouched and resolve references locally.
function check(root: StrictRJSFSchema, field: StrictRJSFSchema, data: unknown, firstOnly: boolean) {
  const [document, schema] = structuredClone([root, field]) as Schema[];
  const refs = index(document);
  if (schema !== document) index(schema);
  return validate(data, schema, '2020-12', refs, firstOnly);
}

// One catalog render checks many values against direct properties of the same
// document. Only those properties already belong to the indexed clone. Detached
// RJSF fields still need check() above to resolve against their own root.
export function createPropertyCheck(root: RJSFSchema) {
  let document: RJSFSchema;
  let refs: ReturnType<typeof index> | undefined;
  return (name: string, value: unknown): boolean => {
    try {
      if (!refs) {
        document = structuredClone(root);
        refs = index(document as Schema);
      }
      const field = document.properties?.[name];
      return field !== undefined && validate(value, field as Schema, '2020-12', refs, true).valid;
    } catch {
      return false;
    }
  };
}

function pointer(root: unknown, location: string, resolveRefs = false): unknown {
  let value = root;
  for (const token of location.split('/').slice(1)) {
    const key = decodeURIComponent(token).replace(/~1/g, '/').replace(/~0/g, '~');
    if (Array.isArray(value)) value = value[Number(key)];
    else if (isPlainObject(value) && Object.prototype.hasOwnProperty.call(value, key)) value = value[key];
    else return;
    if (resolveRefs && key === '$ref' && typeof value === 'string') value = pointer(root, value);
  }
  return value;
}

// cfworker reports both a failing container and its specific child. Present
// one actionable RJSF error per field, preserving JSON Pointer escaping.
const containers = new Set(['properties', 'items', 'if', 'allOf', '$ref']);
const signs: Record<string, string> = { minimum: '>=', maximum: '<=', exclusiveMinimum: '>', exclusiveMaximum: '<' };

function fieldErrors(schema: StrictRJSFSchema, data: unknown): RawValidationError[] {
  const result = check(schema, schema, data, false);
  if (result.valid) return [];
  const parents = new Set<string>();
  for (const { keyword, instanceLocation } of result.errors) {
    let path = instanceLocation;
    if (!containers.has(keyword)) parents.add(path);
    while (path.includes('/')) {
      path = path.slice(0, path.lastIndexOf('/'));
      parents.add(path);
    }
  }
  const errors: RawValidationError[] = [];
  const required = new Set<string>();
  for (const { keyword, instanceLocation, keywordLocation, error } of result.errors) {
    if (containers.has(keyword) && parents.has(instanceLocation)) continue;
    const instancePath = decodeURIComponent(instanceLocation.slice(1));
    const parent = pointer(schema, keywordLocation.slice(0, keywordLocation.lastIndexOf('/')), true);
    const parentSchema = isPlainObject(parent) ? parent : undefined;
    const rule = parentSchema?.[keyword];
    const base = { keyword, instancePath, schemaPath: keywordLocation, parentSchema };
    if (keyword === 'required' && Array.isArray(rule)) {
      const key = instanceLocation + ' ' + keywordLocation;
      if (required.has(key)) continue;
      required.add(key);
      const row = pointer(data, instanceLocation);
      for (const missingProperty of rule) {
        if (!isPlainObject(row) || !Object.prototype.hasOwnProperty.call(row, missingProperty)) {
          errors.push({ ...base, params: { missingProperty }, message: `must have required property '${missingProperty}'` });
        }
      }
      continue;
    }
    let message = error;
    const params: RawValidationError['params'] = {};
    if (typeof rule === 'number') {
      params.limit = rule;
      if (signs[keyword]) message = `must be ${signs[keyword]} ${rule}`;
      if (keyword === 'minItems') message = `must NOT have fewer than ${rule} items`;
      if (keyword === 'maxItems') message = `must NOT have more than ${rule} items`;
    }
    if (keyword === 'type') params.type = rule;
    if (keyword === 'pattern') params.pattern = rule;
    if (keyword === 'enum') params.allowedValues = rule;
    errors.push({ ...base, params, message });
  }
  if (!errors.length) throw new Error('Unmapped validation error');
  return errors;
}

function getNestedValue(source: unknown, pathSegments: string[]): unknown {
  let cursor: unknown = source;
  for (const segment of pathSegments) {
    if (!isPlainObject(cursor) || !Object.prototype.hasOwnProperty.call(cursor, segment)) return undefined;
    cursor = cursor[segment];
  }
  return cursor;
}

function toRjsfErrors<T, S extends StrictRJSFSchema, F extends FormContextType>(
  rawErrors: RawValidationError[],
  uiSchema?: UiSchema<T, S, F>,
): RJSFValidationError[] {
  const seen = new Set<string>();
  const out: RJSFValidationError[] = [];
  for (const err of rawErrors) {
    let property = err.instancePath.replace(/\//g, '.');
    let message = err.message;
    let title = '';
    const missingProperty = typeof err.params.missingProperty === 'string' ? err.params.missingProperty : undefined;
    if (missingProperty) {
      const propPath = property ? `${property}.${missingProperty}` : missingProperty;
      const segments = propPath.replace(/^\./, '').split('.').filter(Boolean);
      const uiTitle = getUiOptions(getNestedValue(uiSchema, segments) as UiSchema<T, S, F> | undefined).title;
      const parentProps = isPlainObject(err.parentSchema?.properties) ? err.parentSchema.properties : undefined;
      const schemaTitle = parentProps && isPlainObject(parentProps[missingProperty]) && typeof parentProps[missingProperty].title === 'string'
        ? parentProps[missingProperty].title
        : undefined;
      title = String(uiTitle ?? schemaTitle ?? '');
      if (title) message = message.replace(`'${missingProperty}'`, `'${title}'`);
      property = propPath;
    } else {
      const segments = property.replace(/^\./, '').split('.').filter(Boolean);
      const uiTitle = getUiOptions(getNestedValue(uiSchema, segments) as UiSchema<T, S, F> | undefined).title;
      const schemaTitle = typeof err.parentSchema?.title === 'string' ? err.parentSchema.title : undefined;
      title = String(uiTitle ?? schemaTitle ?? '');
    }
    const stack = missingProperty
      ? message
      : title
        ? `'${title}' ${message}`.trim()
        : `${property} ${message}`.trim();
    const dedupeKey = `${property}|${err.keyword}|${message}`;
    if (seen.has(dedupeKey)) continue;
    seen.add(dedupeKey);
    out.push({
      name: err.keyword,
      property,
      message,
      params: err.params,
      stack,
      schemaPath: err.schemaPath,
      title,
    });
  }
  return out;
}

export function createCspSafeValidator<
  T = unknown,
  S extends StrictRJSFSchema = RJSFSchema,
  F extends FormContextType = Record<string, unknown>,
>(): ValidatorType<T, S, F> {
  const validator: ValidatorType<T, S, F> = {
    rawValidation<Result = RawValidationError>(schema: S, formData?: T) {
      try {
        const errors = fieldErrors(schema, formData);
        return {
          errors: errors.length > 0 ? (errors as unknown as Result[]) : undefined,
        };
      } catch (err) {
        return {
          validationError: err instanceof Error ? err : new Error(String(err)),
        };
      }
    },

    isValid(schema: S, formData: T | undefined, rootSchema: S): boolean {
      try {
        return check(rootSchema ?? schema, schema, formData, true).valid;
      } catch {
        return false;
      }
    },

    validateFormData(
      formData: T | undefined,
      schema: S,
      customValidate?: CustomValidator<T, S, F>,
      transformErrors?: ErrorTransformer<T, S, F>,
      uiSchema?: UiSchema<T, S, F>,
    ): ValidationData<T> {
      const raw = validator.rawValidation<RawValidationError>(schema, formData);
      let errors = toRjsfErrors(raw.errors ?? [], uiSchema);
      if (raw.validationError) {
        errors = [
          ...errors,
          {
            name: 'validationError',
            property: '.',
            message: raw.validationError.message,
            stack: raw.validationError.message,
            schemaPath: '#',
          },
        ];
      }
      const noProperMetaSchema = Boolean(raw.validationError);
      if (!noProperMetaSchema && typeof transformErrors === 'function') {
        errors = transformErrors(errors, uiSchema);
      }
      let errorSchema: ErrorSchema<T> = toErrorSchema<T>(errors);
      if (typeof customValidate === 'function') {
        const defaultData = formData === undefined ? getDefaultFormState(validator, schema, formData, schema) : formData;
        const errorHandler = customValidate(defaultData as T, createErrorHandler<T>(defaultData as T), uiSchema);
        const userErrorSchema = unwrapErrorHandler<T>(errorHandler);
        const merged = validationDataMerge<T>({ errors, errorSchema }, userErrorSchema);
        errors = merged.errors;
        errorSchema = merged.errorSchema;
      }
      return { errors, errorSchema };
    },

    reset() {
      // Stateless pure interpreter; no compiled cache to clear.
    },
  };
  return validator;
}
