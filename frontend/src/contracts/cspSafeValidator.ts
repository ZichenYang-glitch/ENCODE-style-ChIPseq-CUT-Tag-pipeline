import {
  createErrorHandler,
  deepEquals,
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

const UNSAFE_KEYS = new Set(['__proto__', 'prototype', 'constructor']);
const MAX_DEPTH = 64;

function escapePointer(segment: string): string {
  return segment.replace(/~/g, '~0').replace(/\//g, '~1');
}

function unescapePointer(segment: string): string {
  return segment.replace(/~1/g, '/').replace(/~0/g, '~');
}

function resolveLocalRef(rootSchema: unknown, ref: string): unknown {
  if (ref === '#') return rootSchema;
  if (!ref.startsWith('#/')) {
    throw new Error(`Unsupported remote or non-pointer $ref: ${ref}`);
  }
  const parts = ref.slice(2).split('/').map(unescapePointer);
  let current: unknown = rootSchema;
  for (const part of parts) {
    if (UNSAFE_KEYS.has(part)) throw new Error(`Unsafe $ref segment: ${part}`);
    if (Array.isArray(current)) {
      const idx = Number(part);
      if (!Number.isInteger(idx) || idx < 0 || idx >= current.length) {
        throw new Error(`Unresolvable $ref: ${ref}`);
      }
      current = current[idx];
    } else if (isPlainObject(current) && Object.prototype.hasOwnProperty.call(current, part)) {
      current = current[part];
    } else {
      throw new Error(`Unresolvable $ref: ${ref}`);
    }
  }
  return current;
}

function matchesType(value: unknown, expected: string): boolean {
  switch (expected) {
    case 'null':
      return value === null;
    case 'boolean':
      return typeof value === 'boolean';
    case 'string':
      return typeof value === 'string';
    case 'number':
      return typeof value === 'number' && Number.isFinite(value);
    case 'integer':
      return typeof value === 'number' && Number.isInteger(value);
    case 'array':
      return Array.isArray(value);
    case 'object':
      return value !== null && typeof value === 'object' && !Array.isArray(value);
    default:
      return false;
  }
}

function compileRegex(pattern: string): RegExp {
  try {
    return new RegExp(pattern, 'u');
  } catch {
    return new RegExp(pattern);
  }
}

function toExactDecimal(num: number): { mantissa: bigint; exp10: number } {
  const raw = num.toString().toLowerCase();
  const [coeff, expPart] = raw.split('e');
  const exp = expPart ? Number.parseInt(expPart, 10) : 0;
  const negative = coeff.startsWith('-');
  const unsigned = negative ? coeff.slice(1) : coeff;
  const dotIdx = unsigned.indexOf('.');
  if (dotIdx === -1) {
    const mantissa = BigInt(unsigned);
    return { mantissa: negative ? -mantissa : mantissa, exp10: exp };
  }
  const intPart = unsigned.slice(0, dotIdx);
  const fracPart = unsigned.slice(dotIdx + 1);
  const mantissa = BigInt(`${intPart}${fracPart}`);
  return {
    mantissa: negative ? -mantissa : mantissa,
    exp10: exp - fracPart.length,
  };
}

function isMultipleOf(value: number, divisor: number): boolean {
  if (!Number.isFinite(value)) return false;
  if (divisor <= 0 || !Number.isFinite(divisor)) return true;
  if (value === 0) return true;
  if (Number.isSafeInteger(value) && Number.isSafeInteger(divisor)) {
    return value % divisor === 0;
  }
  const v = toExactDecimal(value);
  const d = toExactDecimal(divisor);
  if (d.mantissa === 0n) return false;
  if (v.mantissa === 0n) return true;
  if (v.exp10 >= d.exp10) {
    const shift = BigInt(v.exp10 - d.exp10);
    return (v.mantissa * 10n ** shift) % d.mantissa === 0n;
  }
  const shift = BigInt(d.exp10 - v.exp10);
  return v.mantissa % (d.mantissa * 10n ** shift) === 0n;
}

function validateNode(
  rootSchema: unknown,
  schema: unknown,
  data: unknown,
  instancePath: string,
  schemaPath: string,
  errors: RawValidationError[],
  depth: number,
  activeRefs: Set<string>,
): void {
  if (depth > MAX_DEPTH) return;
  if (schema === true) return;
  if (schema === false) {
    errors.push({
      keyword: 'false schema',
      instancePath,
      schemaPath,
      params: {},
      message: 'boolean schema is false',
    });
    return;
  }
  if (!isPlainObject(schema)) return;

  // Draft 2020-12: $ref resolves alongside sibling keywords.
  if (typeof schema.$ref === 'string') {
    const refKey = `${instancePath}@@${schema.$ref}`;
    if (!activeRefs.has(refKey)) {
      const target = resolveLocalRef(rootSchema, schema.$ref);
      const nextRefs = new Set(activeRefs);
      nextRefs.add(refKey);
      validateNode(rootSchema, target, data, instancePath, schema.$ref, errors, depth + 1, nextRefs);
    }
  }

  // const
  if (Object.prototype.hasOwnProperty.call(schema, 'const')) {
    if (!deepEquals(data, schema.const)) {
      errors.push({
        keyword: 'const',
        instancePath,
        schemaPath: `${schemaPath}/const`,
        params: { allowedValue: schema.const },
        message: 'must be equal to constant',
        parentSchema: schema,
      });
    }
  }

  // enum
  if (Array.isArray(schema.enum)) {
    if (!schema.enum.some((candidate) => deepEquals(data, candidate))) {
      errors.push({
        keyword: 'enum',
        instancePath,
        schemaPath: `${schemaPath}/enum`,
        params: { allowedValues: schema.enum },
        message: 'must be equal to one of the allowed values',
        parentSchema: schema,
      });
    }
  }

  // type
  if (schema.type !== undefined) {
    const allowedTypes = Array.isArray(schema.type) ? schema.type : [schema.type];
    const validType = allowedTypes.some((entry) => typeof entry === 'string' && matchesType(data, entry));
    if (!validType) {
      errors.push({
        keyword: 'type',
        instancePath,
        schemaPath: `${schemaPath}/type`,
        params: { type: Array.isArray(schema.type) ? schema.type.join(',') : schema.type },
        message: `must be ${allowedTypes.join(' or ')}`,
        parentSchema: schema,
      });
    }
  }

  // numeric constraints
  if (typeof data === 'number' && Number.isFinite(data)) {
    if (typeof schema.minimum === 'number' && data < schema.minimum) {
      errors.push({
        keyword: 'minimum',
        instancePath,
        schemaPath: `${schemaPath}/minimum`,
        params: { comparison: '>=', limit: schema.minimum },
        message: `must be >= ${schema.minimum}`,
        parentSchema: schema,
      });
    }
    if (typeof schema.maximum === 'number' && data > schema.maximum) {
      errors.push({
        keyword: 'maximum',
        instancePath,
        schemaPath: `${schemaPath}/maximum`,
        params: { comparison: '<=', limit: schema.maximum },
        message: `must be <= ${schema.maximum}`,
        parentSchema: schema,
      });
    }
    if (typeof schema.exclusiveMinimum === 'number' && data <= schema.exclusiveMinimum) {
      errors.push({
        keyword: 'exclusiveMinimum',
        instancePath,
        schemaPath: `${schemaPath}/exclusiveMinimum`,
        params: { comparison: '>', limit: schema.exclusiveMinimum },
        message: `must be > ${schema.exclusiveMinimum}`,
        parentSchema: schema,
      });
    }
    if (typeof schema.exclusiveMaximum === 'number' && data >= schema.exclusiveMaximum) {
      errors.push({
        keyword: 'exclusiveMaximum',
        instancePath,
        schemaPath: `${schemaPath}/exclusiveMaximum`,
        params: { comparison: '<', limit: schema.exclusiveMaximum },
        message: `must be < ${schema.exclusiveMaximum}`,
        parentSchema: schema,
      });
    }
    if (typeof schema.multipleOf === 'number' && !isMultipleOf(data, schema.multipleOf)) {
      errors.push({
        keyword: 'multipleOf',
        instancePath,
        schemaPath: `${schemaPath}/multipleOf`,
        params: { multipleOf: schema.multipleOf },
        message: `must be multiple of ${schema.multipleOf}`,
        parentSchema: schema,
      });
    }
  }

  // string constraints
  if (typeof data === 'string') {
    const codePoints = [...data].length;
    if (typeof schema.minLength === 'number' && codePoints < schema.minLength) {
      errors.push({
        keyword: 'minLength',
        instancePath,
        schemaPath: `${schemaPath}/minLength`,
        params: { limit: schema.minLength },
        message: `must NOT have fewer than ${schema.minLength} characters`,
        parentSchema: schema,
      });
    }
    if (typeof schema.maxLength === 'number' && codePoints > schema.maxLength) {
      errors.push({
        keyword: 'maxLength',
        instancePath,
        schemaPath: `${schemaPath}/maxLength`,
        params: { limit: schema.maxLength },
        message: `must NOT have more than ${schema.maxLength} characters`,
        parentSchema: schema,
      });
    }
    if (typeof schema.pattern === 'string') {
      const regex = compileRegex(schema.pattern);
      if (!regex.test(data)) {
        errors.push({
          keyword: 'pattern',
          instancePath,
          schemaPath: `${schemaPath}/pattern`,
          params: { pattern: schema.pattern },
          message: `must match pattern "${schema.pattern}"`,
          parentSchema: schema,
        });
      }
    }
  }

  // array constraints
  if (Array.isArray(data)) {
    if (typeof schema.minItems === 'number' && data.length < schema.minItems) {
      errors.push({
        keyword: 'minItems',
        instancePath,
        schemaPath: `${schemaPath}/minItems`,
        params: { limit: schema.minItems },
        message: `must NOT have fewer than ${schema.minItems} items`,
        parentSchema: schema,
      });
    }
    if (typeof schema.maxItems === 'number' && data.length > schema.maxItems) {
      errors.push({
        keyword: 'maxItems',
        instancePath,
        schemaPath: `${schemaPath}/maxItems`,
        params: { limit: schema.maxItems },
        message: `must NOT have more than ${schema.maxItems} items`,
        parentSchema: schema,
      });
    }
    if (schema.uniqueItems === true) {
      outer: for (let i = 0; i < data.length; i += 1) {
        for (let j = i + 1; j < data.length; j += 1) {
          if (deepEquals(data[i], data[j])) {
            errors.push({
              keyword: 'uniqueItems',
              instancePath,
              schemaPath: `${schemaPath}/uniqueItems`,
              params: { i, j },
              message: `must NOT have duplicate items (items ## ${j} and ${i} are identical)`,
              parentSchema: schema,
            });
            break outer;
          }
        }
      }
    }
    const prefixItems = Array.isArray(schema.prefixItems) ? schema.prefixItems : null;
    if (prefixItems) {
      for (let i = 0; i < Math.min(data.length, prefixItems.length); i += 1) {
        validateNode(rootSchema, prefixItems[i], data[i], `${instancePath}/${i}`, `${schemaPath}/prefixItems/${i}`, errors, depth + 1, activeRefs);
      }
    }
    if (schema.items !== undefined) {
      if (Array.isArray(schema.items)) {
        for (let i = 0; i < Math.min(data.length, schema.items.length); i += 1) {
          validateNode(rootSchema, schema.items[i], data[i], `${instancePath}/${i}`, `${schemaPath}/items/${i}`, errors, depth + 1, activeRefs);
        }
        if (schema.additionalItems !== undefined) {
          for (let i = schema.items.length; i < data.length; i += 1) {
            validateNode(rootSchema, schema.additionalItems, data[i], `${instancePath}/${i}`, `${schemaPath}/additionalItems`, errors, depth + 1, activeRefs);
          }
        }
      } else {
        const start = prefixItems ? prefixItems.length : 0;
        for (let i = start; i < data.length; i += 1) {
          validateNode(rootSchema, schema.items, data[i], `${instancePath}/${i}`, `${schemaPath}/items`, errors, depth + 1, activeRefs);
        }
      }
    }
    if (schema.contains !== undefined) {
      let matchCount = 0;
      for (let i = 0; i < data.length; i += 1) {
        const probe: RawValidationError[] = [];
        validateNode(rootSchema, schema.contains, data[i], `${instancePath}/${i}`, `${schemaPath}/contains`, probe, depth + 1, activeRefs);
        if (probe.length === 0) matchCount += 1;
      }
      const minContains = typeof schema.minContains === 'number' ? schema.minContains : 1;
      if (matchCount < minContains) {
        errors.push({
          keyword: 'contains',
          instancePath,
          schemaPath: `${schemaPath}/contains`,
          params: { minContains },
          message: `must contain at least ${minContains} valid item(s)`,
          parentSchema: schema,
        });
      }
      if (typeof schema.maxContains === 'number' && matchCount > schema.maxContains) {
        errors.push({
          keyword: 'maxContains',
          instancePath,
          schemaPath: `${schemaPath}/maxContains`,
          params: { maxContains: schema.maxContains },
          message: `must contain at most ${schema.maxContains} valid item(s)`,
          parentSchema: schema,
        });
      }
    }
  }

  // object constraints
  if (data !== null && typeof data === 'object' && !Array.isArray(data)) {
    const obj = data as Record<string, unknown>;
    const keys = Object.keys(obj);
    if (typeof schema.minProperties === 'number' && keys.length < schema.minProperties) {
      errors.push({
        keyword: 'minProperties',
        instancePath,
        schemaPath: `${schemaPath}/minProperties`,
        params: { limit: schema.minProperties },
        message: `must NOT have fewer than ${schema.minProperties} properties`,
        parentSchema: schema,
      });
    }
    if (typeof schema.maxProperties === 'number' && keys.length > schema.maxProperties) {
      errors.push({
        keyword: 'maxProperties',
        instancePath,
        schemaPath: `${schemaPath}/maxProperties`,
        params: { limit: schema.maxProperties },
        message: `must NOT have more than ${schema.maxProperties} properties`,
        parentSchema: schema,
      });
    }
    if (Array.isArray(schema.required)) {
      for (const reqKey of schema.required) {
        if (typeof reqKey !== 'string') continue;
        if (!Object.prototype.hasOwnProperty.call(obj, reqKey) || obj[reqKey] === undefined) {
          errors.push({
            keyword: 'required',
            instancePath,
            schemaPath: `${schemaPath}/required`,
            params: { missingProperty: reqKey },
            message: `must have required property '${reqKey}'`,
            parentSchema: schema,
          });
        }
      }
    }
    if (schema.propertyNames !== undefined) {
      for (const key of keys) {
        validateNode(rootSchema, schema.propertyNames, key, `${instancePath}/${escapePointer(key)}`, `${schemaPath}/propertyNames`, errors, depth + 1, activeRefs);
      }
    }

    const properties = isPlainObject(schema.properties) ? schema.properties : null;
    const patternEntries = isPlainObject(schema.patternProperties)
      ? Object.entries(schema.patternProperties).map(([pat, sub]) => [compileRegex(pat), pat, sub] as const)
      : [];

    for (const key of keys) {
      if (obj[key] === undefined) continue;
      let matched = false;
      const propPath = `${instancePath}/${escapePointer(key)}`;
      if (properties && Object.prototype.hasOwnProperty.call(properties, key)) {
        matched = true;
        validateNode(rootSchema, properties[key], obj[key], propPath, `${schemaPath}/properties/${escapePointer(key)}`, errors, depth + 1, activeRefs);
      }
      for (const [regex, pat, sub] of patternEntries) {
        if (regex.test(key)) {
          matched = true;
          validateNode(rootSchema, sub, obj[key], propPath, `${schemaPath}/patternProperties/${escapePointer(pat)}`, errors, depth + 1, activeRefs);
        }
      }
      if (!matched && schema.additionalProperties !== undefined) {
        if (schema.additionalProperties === false) {
          errors.push({
            keyword: 'additionalProperties',
            instancePath,
            schemaPath: `${schemaPath}/additionalProperties`,
            params: { additionalProperty: key },
            message: `must NOT have additional properties ('${key}')`,
            parentSchema: schema,
          });
        } else if (isPlainObject(schema.additionalProperties)) {
          validateNode(rootSchema, schema.additionalProperties, obj[key], propPath, `${schemaPath}/additionalProperties`, errors, depth + 1, activeRefs);
        }
      }
    }

    if (isPlainObject(schema.dependentRequired)) {
      for (const [prop, deps] of Object.entries(schema.dependentRequired)) {
        if (!Object.prototype.hasOwnProperty.call(obj, prop) || obj[prop] === undefined || !Array.isArray(deps)) continue;
        const missing = deps.filter((d) => typeof d === 'string' && (!Object.prototype.hasOwnProperty.call(obj, d) || obj[d] === undefined));
        if (missing.length > 0) {
          errors.push({
            keyword: 'dependentRequired',
            instancePath,
            schemaPath: `${schemaPath}/dependentRequired`,
            params: { property: prop, deps: missing.join(', ') },
            message: `must have properties ${missing.join(', ')} when property '${prop}' is present`,
            parentSchema: schema,
          });
        }
      }
    }

    if (isPlainObject(schema.dependentSchemas)) {
      for (const [prop, sub] of Object.entries(schema.dependentSchemas)) {
        if (!Object.prototype.hasOwnProperty.call(obj, prop) || obj[prop] === undefined) continue;
        validateNode(rootSchema, sub, data, instancePath, `${schemaPath}/dependentSchemas/${escapePointer(prop)}`, errors, depth + 1, activeRefs);
      }
    }

    if (isPlainObject(schema.dependencies)) {
      for (const [prop, dep] of Object.entries(schema.dependencies)) {
        if (!Object.prototype.hasOwnProperty.call(obj, prop) || obj[prop] === undefined) continue;
        if (Array.isArray(dep)) {
          const missing = dep.filter((d) => typeof d === 'string' && (!Object.prototype.hasOwnProperty.call(obj, d) || obj[d] === undefined));
          if (missing.length > 0) {
            errors.push({
              keyword: 'dependencies',
              instancePath,
              schemaPath: `${schemaPath}/dependencies`,
              params: { property: prop, deps: missing.join(', ') },
              message: `must have properties ${missing.join(', ')} when property '${prop}' is present`,
              parentSchema: schema,
            });
          }
        } else {
          validateNode(rootSchema, dep, data, instancePath, `${schemaPath}/dependencies/${escapePointer(prop)}`, errors, depth + 1, activeRefs);
        }
      }
    }
  }

  // composition keywords
  if (Array.isArray(schema.allOf)) {
    schema.allOf.forEach((sub, idx) => {
      validateNode(rootSchema, sub, data, instancePath, `${schemaPath}/allOf/${idx}`, errors, depth + 1, activeRefs);
    });
  }

  if (Array.isArray(schema.anyOf)) {
    const branchErrors: RawValidationError[][] = [];
    let anyPassed = false;
    for (let i = 0; i < schema.anyOf.length; i += 1) {
      const probe: RawValidationError[] = [];
      validateNode(rootSchema, schema.anyOf[i], data, instancePath, `${schemaPath}/anyOf/${i}`, probe, depth + 1, activeRefs);
      if (probe.length === 0) {
        anyPassed = true;
        break;
      }
      branchErrors.push(probe);
    }
    if (!anyPassed) {
      for (const probe of branchErrors) errors.push(...probe);
      errors.push({
        keyword: 'anyOf',
        instancePath,
        schemaPath: `${schemaPath}/anyOf`,
        params: {},
        message: 'must match a schema in anyOf',
        parentSchema: schema,
      });
    }
  }

  if (Array.isArray(schema.oneOf)) {
    let passedCount = 0;
    const branchErrors: RawValidationError[][] = [];
    for (let i = 0; i < schema.oneOf.length; i += 1) {
      const probe: RawValidationError[] = [];
      validateNode(rootSchema, schema.oneOf[i], data, instancePath, `${schemaPath}/oneOf/${i}`, probe, depth + 1, activeRefs);
      if (probe.length === 0) passedCount += 1;
      else branchErrors.push(probe);
    }
    if (passedCount !== 1) {
      if (passedCount === 0) {
        for (const probe of branchErrors) errors.push(...probe);
      }
      errors.push({
        keyword: 'oneOf',
        instancePath,
        schemaPath: `${schemaPath}/oneOf`,
        params: { passingSchemas: passedCount },
        message: 'must match exactly one schema in oneOf',
        parentSchema: schema,
      });
    }
  }

  if (schema.not !== undefined) {
    const probe: RawValidationError[] = [];
    validateNode(rootSchema, schema.not, data, instancePath, `${schemaPath}/not`, probe, depth + 1, activeRefs);
    if (probe.length === 0) {
      errors.push({
        keyword: 'not',
        instancePath,
        schemaPath: `${schemaPath}/not`,
        params: {},
        message: 'must NOT be valid',
        parentSchema: schema,
      });
    }
  }

  if (schema.if !== undefined) {
    const probe: RawValidationError[] = [];
    validateNode(rootSchema, schema.if, data, instancePath, `${schemaPath}/if`, probe, depth + 1, activeRefs);
    if (probe.length === 0) {
      if (schema.then !== undefined) {
        validateNode(rootSchema, schema.then, data, instancePath, `${schemaPath}/then`, errors, depth + 1, activeRefs);
      }
    } else if (schema.else !== undefined) {
      validateNode(rootSchema, schema.else, data, instancePath, `${schemaPath}/else`, errors, depth + 1, activeRefs);
    }
  }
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
      const errors: RawValidationError[] = [];
      try {
        validateNode(schema, schema, formData, '', '#', errors, 0, new Set());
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
      const errors: RawValidationError[] = [];
      try {
        validateNode(rootSchema ?? schema, schema, formData, '', '#', errors, 0, new Set());
        return errors.length === 0;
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
