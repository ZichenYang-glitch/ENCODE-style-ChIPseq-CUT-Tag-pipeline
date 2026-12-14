import { retrieveSchema, type RJSFSchema } from '@rjsf/utils';
import { isPlainObject } from './jsonSafety';
import { rjsfValidator } from './schemaContract';

const statuses = ['editable', 'fixed', 'reference', 'managed', 'unmapped'] as const;

export interface Parameter {
  name: string;
  group: string;
  status: typeof statuses[number];
  hidden?: boolean;
  choices?: string[];
}

function isParameter(item: unknown): item is Parameter {
  return isPlainObject(item) && typeof item.name === 'string' && !!item.name &&
    typeof item.group === 'string' && statuses.some(status => status === item.status) &&
    (item.hidden === undefined || typeof item.hidden === 'boolean') &&
    (item.choices === undefined || (Array.isArray(item.choices) && item.choices.every(choice => typeof choice === 'string')));
}

// The editor, initial draft and review must agree on whether settings are sparse.
export function readParameterCatalog(schema: RJSFSchema): Parameter[] | null {
  const items: unknown = schema['x-helixweave-parameters'];
  return Array.isArray(items) && items.length && items.every(isParameter) ? items : null;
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
