import { deepEquals, type ObjectFieldTemplateProps, type RJSFSchema } from '@rjsf/utils';
import { Check, RotateCcw, X } from 'lucide-react';
import { createContext, useContext, useMemo, type ReactNode } from 'react';
import { DraftInputContext } from '../../../components/rjsf';
import { StatusGlyph } from '../../../components/scientific/StatusPill';
import { Button } from '../../../components/ui/button';
import type { InvalidInput } from '../../../contracts/draft';
import { isPlainObject } from '../../../contracts/jsonSafety';
import type { Parameter } from '../../../contracts/parameterCatalog';
import { parameterDetails, rjsfValidator } from '../../../contracts/schemaContract';
import type { JsonObject, JsonValue } from '../../../contracts/types';
import { matchesParameter, parameterReasons, projectedParameters } from '../../packs/parameterView';

export type CatalogParameter = Parameter & { details?: RJSFSchema };

export type CatalogValueState =
  | 'invalid'
  | 'readonly_override'
  | 'missing_required'
  | 'modified'
  | 'explicit_default'
  | 'set'
  | 'default'
  | 'unset';

export interface CatalogParameterInspection {
  item: CatalogParameter;
  editable: boolean;
  isRequired: boolean;
  hasValue: boolean;
  currentValue: JsonValue | undefined;
  hasDefault: boolean;
  defaultValue: JsonValue | undefined;
  hasInvalidInput: boolean;
  isSchemaInvalid: boolean;
  state: CatalogValueState;
  needsAttention: boolean;
  isConfigured: boolean;
  isPriority: boolean;
  examples: JsonValue[];
  constraints: string[];
}

export function parametersForView(schema: RJSFSchema): CatalogParameter[] | null {
  return projectedParameters(schema)?.map(item => ({ ...item, details: parameterDetails(schema, item.name) })) ?? null;
}

function hasOwnDefined(object: JsonObject | undefined, key: string): boolean {
  return Boolean(object && Object.prototype.hasOwnProperty.call(object, key) && object[key] !== undefined);
}

function resolvedNodeSchemas(node: unknown, rootSchema: RJSFSchema, seen = new Set<object>()): RJSFSchema[] {
  if (!isPlainObject(node) || seen.has(node)) return [];
  seen.add(node);
  const out: RJSFSchema[] = [];
  if (typeof node.$ref === 'string' && node.$ref.startsWith('#/')) {
    const parts = node.$ref.slice(2).split('/').map(part => part.replace(/~1/g, '/').replace(/~0/g, '~'));
    let target: unknown = rootSchema;
    for (const part of parts) {
      if (!isPlainObject(target) || !Object.prototype.hasOwnProperty.call(target, part)) {
        target = undefined;
        break;
      }
      target = target[part];
    }
    out.push(...resolvedNodeSchemas(target, rootSchema, seen));
  }
  out.push(node as RJSFSchema);
  for (const combiner of ['allOf', 'anyOf', 'oneOf'] as const) {
    const list = node[combiner];
    if (Array.isArray(list)) {
      for (const branch of list) out.push(...resolvedNodeSchemas(branch, rootSchema, seen));
    }
  }
  for (const conditional of ['then', 'else'] as const) {
    if (node[conditional] !== undefined) out.push(...resolvedNodeSchemas(node[conditional], rootSchema, seen));
  }
  return out;
}

function allowsNumericTextInput(node: unknown, rootSchema: RJSFSchema, dynamicFallback = false): boolean {
  if (node === undefined) return dynamicFallback;
  if (!isPlainObject(node)) return node === true && dynamicFallback;
  const branches = resolvedNodeSchemas(node, rootSchema);
  if (branches.some(b => Array.isArray(b.enum) || b.const !== undefined)) return false;
  return branches.some(
    b => b.type === 'number' || b.type === 'integer' ||
      (Array.isArray(b.type) && (b.type.includes('number') || b.type.includes('integer'))),
  );
}

function inspectSchemaNodeStructure(node: unknown, rootSchema: RJSFSchema) {
  const branches = isPlainObject(node) ? resolvedNodeSchemas(node, rootSchema) : [];
  const propMap = new Map<string, unknown>();
  for (const branch of branches) {
    if (!isPlainObject(branch.properties)) continue;
    for (const [prop, def] of Object.entries(branch.properties)) {
      if (!['__proto__', 'prototype', 'constructor'].includes(prop) && !propMap.has(prop)) {
        propMap.set(prop, def);
      }
    }
  }
  const arrayBranches = branches.filter(
    b => b.type === 'array' || (Array.isArray(b.type) && b.type.includes('array')) || 'items' in b || 'prefixItems' in b,
  );
  const objectBranches = branches.filter(
    b => b.type === 'object' || (Array.isArray(b.type) && b.type.includes('object')) ||
      isPlainObject(b.properties) || isPlainObject(b.patternProperties) ||
      b.additionalProperties === true || isPlainObject(b.additionalProperties),
  );
  const hasDynamicObjectProps = objectBranches.some(
    b => b.additionalProperties === true || isPlainObject(b.additionalProperties) ||
      isPlainObject(b.patternProperties) ||
      ((b.type === 'object' || (Array.isArray(b.type) && b.type.includes('object'))) &&
        b.additionalProperties !== false && !isPlainObject(b.properties)),
  );
  const fallbackSchema = hasDynamicObjectProps
    ? objectBranches.map(b => (isPlainObject(b.additionalProperties) ? b.additionalProperties : undefined)).find(Boolean)
    : undefined;
  const allowsUntypedAdditional = hasDynamicObjectProps && objectBranches.some(
    b => b.additionalProperties === true ||
      ((b.type === 'object' || (Array.isArray(b.type) && b.type.includes('object'))) &&
        b.additionalProperties !== false && b.additionalProperties === undefined && !isPlainObject(b.properties)),
  );
  const arrayItemSchema = (idx: number) => {
    const prefixSchema = arrayBranches
      .map(b => (Array.isArray(b.prefixItems) ? b.prefixItems[idx] : undefined))
      .find(item => item !== undefined);
    return prefixSchema ?? arrayBranches.map(b => b.items).find(item => item !== undefined);
  };
  return { propMap, arrayBranches, hasDynamicObjectProps, fallbackSchema, allowsUntypedAdditional, arrayItemSchema };
}

// Resolve RJSF field IDs using runtime row ownership when available and
// falling back to editable numeric leaf schemas so colliding IDs like
// nested `count.limit` and sibling `count_limit` stay isolated.
export function fieldInvalidInputIds(
  rootSchema: RJSFSchema,
  fieldSchema: unknown,
  name: string,
  fieldValue: JsonValue | undefined,
  invalidInputs: ReadonlyMap<string, InvalidInput>,
): string[] {
  if (invalidInputs.size === 0 || !isPlainObject(fieldSchema)) return [];
  const rootId = `root_${name}`;
  const siblingIds = Object.keys(rootSchema.properties ?? {})
    .filter(prop => prop !== name)
    .map(prop => `root_${prop}`);
  const nestedSiblings = siblingIds.filter(sibling => sibling.startsWith(`${rootId}_`));
  const isSiblingId = (id: string) => nestedSiblings.some(sibling => id === sibling || id.startsWith(`${sibling}_`));
  const keys = [...invalidInputs.keys()];
  const matched = new Set<string>();

  function collect(node: unknown, val: JsonValue | undefined, id: string, dynamicFallback = false, visited = new Set<string>()) {
    if (visited.has(id) || (!isPlainObject(node) && !dynamicFallback)) return;
    visited.add(id);
    if (invalidInputs.has(id) && allowsNumericTextInput(node, rootSchema, dynamicFallback)) {
      matched.add(id);
    }

    const childPrefix = `${id}_`;
    const candidates = keys.filter(key => key.startsWith(childPrefix));
    if (candidates.length === 0) return;

    const { propMap, arrayBranches, hasDynamicObjectProps, fallbackSchema, allowsUntypedAdditional, arrayItemSchema } =
      inspectSchemaNodeStructure(node, rootSchema);

    if (arrayBranches.length > 0) {
      const indices = new Set<number>(Array.isArray(val) ? val.map((_, idx) => idx) : []);
      for (const candidate of candidates) {
        if (isSiblingId(candidate)) continue;
        const match = /^(\d+)(?:_|$)/.exec(candidate.slice(childPrefix.length));
        if (match) indices.add(Number(match[1]));
      }
      for (const idx of indices) {
        collect(arrayItemSchema(idx), Array.isArray(val) ? val[idx] : undefined, `${id}_${idx}`, false, visited);
      }
    }

    for (const [childKey, childSchema] of propMap) {
      const childVal = isPlainObject(val) ? val[childKey] : undefined;
      collect(childSchema, childVal, `${id}_${childKey}`, false, visited);
    }

    if (hasDynamicObjectProps) {
      if (isPlainObject(val)) {
        for (const key of Object.keys(val)) {
          if (['__proto__', 'prototype', 'constructor'].includes(key) || propMap.has(key)) continue;
          const childId = `${id}_${key}`;
          if (!isSiblingId(childId)) {
            collect(fallbackSchema, val[key], childId, allowsUntypedAdditional && fallbackSchema === undefined, visited);
          }
        }
      }
      for (const candidate of candidates) {
        if (!matched.has(candidate) && !isSiblingId(candidate) &&
            (fallbackSchema ? allowsNumericTextInput(fallbackSchema, rootSchema, false) : allowsUntypedAdditional)) {
          matched.add(candidate);
        }
      }
    }
  }

  collect(fieldSchema, fieldValue, rootId);
  return [...matched];
}

/**
 * Resolve an RJSF widget ID within a catalog parameter row to its exact
 * `['config', ...segments]` path without splitting underscore-containing keys.
 */
export function resolveCatalogInputPath(
  rootSchema: RJSFSchema,
  fieldSchema: unknown,
  name: string,
  fieldValue: JsonValue | undefined,
  rawId: string,
): string[] {
  const rootId = `root_${name}`;
  if (rawId === rootId) return ['config', name];
  if (!rawId.startsWith(`${rootId}_`) || !isPlainObject(fieldSchema)) return ['config', name];

  function resolve(
    node: unknown,
    val: JsonValue | undefined,
    rest: string,
    visited = new Set<string>(),
  ): string[] | null {
    if (!rest) return [];
    const visitKey = `${rest}:${visited.size}`;
    if (visited.has(visitKey)) return null;
    if (node === undefined) return [rest];
    if (!isPlainObject(node)) return null;

    const { propMap, arrayBranches, hasDynamicObjectProps, fallbackSchema, allowsUntypedAdditional, arrayItemSchema } =
      inspectSchemaNodeStructure(node, rootSchema);

    for (const [childKey, childSchema] of propMap) {
      if (rest === childKey && allowsNumericTextInput(childSchema, rootSchema, false)) {
        return [childKey];
      }
      if (rest.startsWith(`${childKey}_`)) {
        const nextVisited = new Set(visited);
        nextVisited.add(visitKey);
        const childVal = isPlainObject(val) ? val[childKey] : undefined;
        const sub = resolve(childSchema, childVal, rest.slice(childKey.length + 1), nextVisited);
        if (sub) return [childKey, ...sub];
      }
    }
    for (const [childKey] of propMap) {
      if (rest === childKey) return [childKey];
    }

    if (arrayBranches.length > 0) {
      const match = /^(\d+)(?:_(.*))?$/.exec(rest);
      if (match) {
        const idx = Number(match[1]);
        const subRest = match[2];
        if (subRest === undefined) return [String(idx)];
        const nextVisited = new Set(visited);
        nextVisited.add(visitKey);
        const sub = resolve(arrayItemSchema(idx), Array.isArray(val) ? val[idx] : undefined, subRest, nextVisited);
        if (sub) return [String(idx), ...sub];
      }
    }

    if (hasDynamicObjectProps) {
      if (isPlainObject(val)) {
        for (const key of Object.keys(val)) {
          if (['__proto__', 'prototype', 'constructor'].includes(key) || propMap.has(key)) continue;
          if (rest === key) return [key];
          if (rest.startsWith(`${key}_`)) {
            const nextVisited = new Set(visited);
            nextVisited.add(visitKey);
            const sub = resolve(fallbackSchema, val[key], rest.slice(key.length + 1), nextVisited);
            if (sub) return [key, ...sub];
          }
        }
      }
      if (fallbackSchema ? allowsNumericTextInput(fallbackSchema, rootSchema, false) : allowsUntypedAdditional) {
        return [rest];
      }
    }

    return null;
  }

  const subPath = resolve(fieldSchema, fieldValue, rawId.slice(rootId.length + 1));
  return subPath ? ['config', name, ...subPath] : ['config', name];
}

function scalarExamples(field: unknown, details: RJSFSchema | undefined, rootSchema: RJSFSchema): JsonValue[] {
  if (!isPlainObject(field) || Array.isArray(field.enum) || field.type === 'boolean') return [];
  if (Array.isArray(details?.enum) || details?.type === 'boolean' || !Array.isArray(details?.examples)) return [];
  const seen = new Set<string>();
  const valid: JsonValue[] = [];
  for (const example of details.examples) {
    if (typeof example !== 'string' && typeof example !== 'number' && typeof example !== 'boolean') continue;
    if (!rjsfValidator.isValid(field, example, rootSchema)) continue;
    const key = JSON.stringify(example);
    if (seen.has(key)) continue;
    seen.add(key);
    valid.push(example);
    if (valid.length >= 6) break;
  }
  return valid;
}

function constraintHints(field: unknown, details: RJSFSchema | undefined): string[] {
  if (!isPlainObject(field) || !isPlainObject(details)) return [];
  if (Array.isArray(field.enum) || Array.isArray(details.enum) || field.type === 'boolean' || details.type === 'boolean') {
    return [];
  }
  const hints: string[] = [];
  if (typeof details.minimum === 'number') hints.push(`Min ${details.minimum}`);
  else if (typeof details.exclusiveMinimum === 'number') hints.push(`> ${details.exclusiveMinimum}`);
  if (typeof details.maximum === 'number') hints.push(`Max ${details.maximum}`);
  else if (typeof details.exclusiveMaximum === 'number') hints.push(`< ${details.exclusiveMaximum}`);
  if (!hints.length && typeof details.minLength === 'number' && details.minLength > 0) {
    hints.push(`Min length ${details.minLength}`);
  }
  return hints;
}

export function inspectCatalogParameter(
  item: CatalogParameter,
  schema: RJSFSchema,
  formData: JsonObject | undefined,
  unownedInvalidInputs: ReadonlyMap<string, InvalidInput>,
  rowOwnedInputs?: ReadonlyMap<string, InvalidInput>,
): CatalogParameterInspection {
  const { name, status, details } = item;
  const editable = status === 'editable';
  const field = Object.prototype.hasOwnProperty.call(schema.properties ?? {}, name) ? schema.properties?.[name] : undefined;
  const isRequired = Boolean(schema.required?.includes(name));
  const hasValue = hasOwnDefined(formData, name);
  const currentValue = hasValue ? formData![name] : undefined;
  const hasDefault = editable && details?.default !== undefined;
  const defaultValue = hasDefault ? details!.default : undefined;
  const hasInvalidInput = editable
    ? Boolean(rowOwnedInputs && rowOwnedInputs.size > 0) ||
      fieldInvalidInputIds(schema, field, name, currentValue, unownedInvalidInputs).length > 0
    : false;
  const isSchemaInvalid = !editable
    ? hasValue
    : Boolean(hasValue && isPlainObject(field) && !rjsfValidator.isValid(field, currentValue, schema));

  let state: CatalogValueState;
  if (!editable && hasValue) state = 'readonly_override';
  else if (hasInvalidInput || isSchemaInvalid) state = 'invalid';
  else if (!hasValue && isRequired) state = 'missing_required';
  else if (hasValue && hasDefault) state = deepEquals(currentValue, defaultValue) ? 'explicit_default' : 'modified';
  else if (hasValue) state = 'set';
  else if (hasDefault) state = 'default';
  else state = 'unset';

  const needsAttention = state === 'invalid' || state === 'readonly_override' || state === 'missing_required';
  const isConfigured = hasValue || hasInvalidInput;
  const isPriority = isRequired || needsAttention || isConfigured;

  return {
    item,
    editable,
    isRequired,
    hasValue,
    currentValue,
    hasDefault,
    defaultValue,
    hasInvalidInput,
    isSchemaInvalid,
    state,
    needsAttention,
    isConfigured,
    isPriority,
    examples: editable ? scalarExamples(field, details, schema) : [],
    constraints: editable ? constraintHints(field, details) : [],
  };
}

export function isCatalogParameterPriority(
  item: CatalogParameter,
  schema: RJSFSchema,
  formData: JsonObject | undefined,
  unownedInvalidInputs: ReadonlyMap<string, InvalidInput>,
  rowOwnedInputs?: ReadonlyMap<string, InvalidInput>,
): boolean {
  return inspectCatalogParameter(item, schema, formData, unownedInvalidInputs, rowOwnedInputs).isPriority;
}

export function formatCatalogValue(value: JsonValue | undefined): string {
  if (value === undefined) return '';
  const encoded = JSON.stringify(value);
  if (encoded === undefined) return '';
  return encoded.length > 36 ? `${encoded.slice(0, 33)}…` : encoded;
}

const STATE_BADGES: Record<CatalogValueState, {
  label: string;
  className: string;
  icon: 'failed' | 'check' | 'pending' | null;
}> = {
  invalid: { label: 'Invalid value', className: 'bg-[var(--hw-tint-failed)] text-status-failed', icon: 'failed' },
  readonly_override: { label: 'Read-only override', className: 'bg-[var(--hw-tint-failed)] text-status-failed', icon: 'failed' },
  missing_required: { label: 'Required', className: 'bg-[var(--hw-tint-failed)] text-status-failed', icon: 'failed' },
  modified: { label: 'Modified', className: 'bg-[var(--hw-tint-running)] text-status-running', icon: 'check' },
  explicit_default: { label: 'Explicit default', className: 'bg-[var(--hw-tint-cached)] text-status-cached', icon: 'check' },
  set: { label: 'Set', className: 'bg-[var(--hw-tint-published)] text-status-published', icon: 'check' },
  default: { label: 'Using default', className: 'bg-surface-inset text-ink-muted', icon: 'pending' },
  unset: { label: 'Not set', className: 'text-ink-muted', icon: null },
};

function StateGlyph({ icon }: { icon: 'failed' | 'check' | 'pending' | null }) {
  if (icon === 'failed') return <StatusGlyph status="FAILED" />;
  if (icon === 'pending') return <StatusGlyph status="PENDING" />;
  if (icon === 'check') return <Check aria-hidden="true" size={12} className="shrink-0" />;
  return null;
}

interface ParameterView {
  parameters: CatalogParameter[];
  query: string;
  showAll: boolean;
  showHidden: boolean;
  focusOnly: boolean;
  disabled: boolean;
  resetCounts: Readonly<Record<string, number>>;
  rowInvalidInputs?: ReadonlyMap<string, ReadonlyMap<string, InvalidInput>>;
  unownedInvalidInputs?: ReadonlyMap<string, InvalidInput>;
  onSetInvalidInput?: (ownerName: string, id: string, input?: InvalidInput) => void;
  onUpdateField: (name: string, nextValue: JsonValue | undefined, resetControl?: boolean, focusField?: boolean) => void;
  onJumpToField: (name: string) => void;
  onShowAllEditable: () => void;
}
export const ParameterViewContext = createContext<ParameterView | null>(null);

function CatalogRowInputScope({
  name,
  schema,
  fieldSchema,
  fieldValue,
  rowOwnedInputs,
  unownedInvalidInputs,
  onSetInvalidInput,
  children,
}: {
  name: string;
  schema: RJSFSchema;
  fieldSchema: unknown;
  fieldValue: JsonValue | undefined;
  rowOwnedInputs?: ReadonlyMap<string, InvalidInput>;
  unownedInvalidInputs?: ReadonlyMap<string, InvalidInput>;
  onSetInvalidInput?: (ownerName: string, id: string, input?: InvalidInput) => void;
  children: ReactNode;
}) {
  const outer = useContext(DraftInputContext);
  const fallbackSource = unownedInvalidInputs ?? outer.invalidInputs;
  const value = useMemo(() => {
    const owned = new Map<string, InvalidInput>();
    for (const id of fieldInvalidInputIds(schema, fieldSchema, name, fieldValue, fallbackSource)) {
      const input = fallbackSource.get(id);
      if (input) owned.set(id, input);
    }
    if (rowOwnedInputs) {
      for (const [rawId, input] of rowOwnedInputs) owned.set(rawId, input);
    }
    const matchesOuter = owned.size === outer.invalidInputs.size &&
      [...owned.entries()].every(([id, input]) => outer.invalidInputs.get(id) === input);
    return {
      invalidInputs: matchesOuter ? outer.invalidInputs : owned,
      setInvalidInput: onSetInvalidInput
        ? (id: string, input?: InvalidInput) => onSetInvalidInput(name, id, input)
        : outer.setInvalidInput,
    };
  }, [name, schema, fieldSchema, fieldValue, rowOwnedInputs, fallbackSource, outer.invalidInputs, outer.setInvalidInput, onSetInvalidInput]);

  return <DraftInputContext.Provider value={value}>{children}</DraftInputContext.Provider>;
}

// The root template arranges the existing RJSF widgets. Filtering never
// changes the schema, form data, validation or the widgets for nested objects.
export function ParameterCatalog({ properties, schema, formData, description }: ObjectFieldTemplateProps) {
  const {
    parameters, query, showAll, showHidden, focusOnly, disabled,
    resetCounts, rowInvalidInputs, unownedInvalidInputs, onSetInvalidInput,
    onUpdateField, onJumpToField, onShowAllEditable,
  } = useContext(ParameterViewContext)!;
  const { invalidInputs } = useContext(DraftInputContext);
  const fallbackInputs = unownedInvalidInputs ?? invalidInputs;
  const controls = new Map(properties.map(field => [field.name, field.content]));
  const draft = isPlainObject(formData) ? (formData as JsonObject) : undefined;
  const knownNames = new Set(parameters.map(item => item.name));
  const unknownKeys = draft
    ? Object.keys(draft).filter(key => !knownNames.has(key) && draft[key] !== undefined)
    : [];

  const inspected = parameters.map(item =>
    inspectCatalogParameter(item, schema, draft, fallbackInputs, rowInvalidInputs?.get(item.name)),
  );
  const priorityItems = inspected.filter(entry => entry.isPriority);
  const editableCount = inspected.filter(entry => entry.editable).length;
  const requiredCount = inspected.filter(entry => entry.isRequired).length;
  const attentionCount = inspected.filter(entry => entry.needsAttention).length + unknownKeys.length;
  const configuredItems = inspected.filter(entry => entry.isConfigured);
  const modifiedCount = configuredItems.filter(entry => entry.state === 'modified').length;
  const explicitDefaultCount = configuredItems.filter(entry => entry.state === 'explicit_default').length;

  const groups = new Map<string, CatalogParameterInspection[]>();
  for (const entry of inspected) {
    const { item, editable, isPriority } = entry;
    if (query) {
      if (!matchesParameter(item, query, item.details?.title)) continue;
    } else {
      if (!editable && !showAll && !isPriority) continue;
      if (item.hidden && !showHidden && !isPriority) continue;
      if (focusOnly && !isPriority) continue;
    }
    if (!groups.has(item.group)) groups.set(item.group, []);
    groups.get(item.group)!.push(entry);
  }

  const showSummary = (!query && (editableCount > 0 || priorityItems.length > 0)) || unknownKeys.length > 0;

  return (
    <>
      {description}
      {showSummary && (
        <section
          aria-label="Parameter summary"
          data-catalog-summary=""
          tabIndex={-1}
          className="mb-3 rounded-lg border border-border-hairline bg-surface-inset/45 p-2.5 text-xs outline-none"
        >
          <div className="flex flex-wrap items-center justify-between gap-2">
            <div className="flex flex-wrap items-center gap-x-3 gap-y-1">
              {attentionCount > 0 && (
                <span className="inline-flex items-center gap-1 font-medium text-status-failed">
                  <StatusGlyph status="FAILED" />
                  {attentionCount} {attentionCount === 1 ? 'needs' : 'need'} attention
                </span>
              )}
              {requiredCount > 0 && (
                <span className="font-medium text-ink">{requiredCount} required</span>
              )}
              {configuredItems.length > 0 ? (
                <span className="font-medium text-ink">
                  {configuredItems.length} set by you
                  {(modifiedCount > 0 || explicitDefaultCount > 0) && (
                    <span className="ml-1 font-normal text-ink-muted">
                      ({[
                        modifiedCount > 0 ? `${modifiedCount} modified` : '',
                        explicitDefaultCount > 0 ? `${explicitDefaultCount} explicit default` : '',
                      ].filter(Boolean).join(', ')})
                    </span>
                  )}
                </span>
              ) : attentionCount === 0 && requiredCount === 0 && (
                <span className="text-ink-muted">All parameters currently use Pack or upstream defaults.</span>
              )}
            </div>
            {focusOnly && !query && (
              <Button type="button" size="sm" variant="ghost" onClick={onShowAllEditable}>
                Show all editable
              </Button>
            )}
          </div>
          {!query && priorityItems.length > 0 && (
            <div className="mt-2 flex flex-wrap gap-1.5" role="group" aria-label="Jump to priority parameters">
              {priorityItems.map(entry => {
                const { item, state, hasValue, hasInvalidInput, currentValue } = entry;
                const badge = STATE_BADGES[state];
                const label = typeof item.details?.title === 'string' && item.details.title ? item.details.title : item.name;
                const stateLabel = state === 'invalid' && hasInvalidInput ? 'Invalid input' : badge.label;
                const preview = hasValue ? formatCatalogValue(currentValue) : '';
                return (
                  <button
                    key={item.name}
                    type="button"
                    onClick={() => onJumpToField(item.name)}
                    className="inline-flex min-h-7 max-w-full items-center gap-1.5 rounded-md border border-border-hairline bg-surface px-2 py-1 text-left text-xs text-ink transition-colors hover:border-border-strong hover:bg-surface-hover"
                  >
                    <StateGlyph icon={badge.icon} />
                    <span className="truncate font-medium">{label}</span>
                    {preview && <span className="font-mono text-[11px] text-ink-muted tnum">= {preview}</span>}
                    <span className="text-[11px] text-ink-muted">· {stateLabel}</span>
                  </button>
                );
              })}
            </div>
          )}
          {unknownKeys.length > 0 && (
            <div className="mt-2 space-y-1.5">
              {unknownKeys.map(key => (
                <div
                  key={key}
                  className="flex flex-wrap items-center justify-between gap-2 rounded-md border border-status-failed/40 bg-[var(--hw-tint-failed)] px-2.5 py-1.5 text-xs text-status-failed"
                >
                  <span className="min-w-0 [overflow-wrap:anywhere]">
                    <StatusGlyph status="FAILED" className="mr-1.5" />
                    Undeclared key <code>{key}</code> = <code>{formatCatalogValue(draft?.[key])}</code> · Not declared by this Pack
                  </span>
                  <Button
                    type="button"
                    size="sm"
                    variant="ghost"
                    disabled={disabled}
                    aria-label={`Remove ${key}`}
                    onClick={() => onUpdateField(key, undefined, true, true)}
                  >
                    <X aria-hidden="true" size={12} /> Remove
                  </Button>
                </div>
              ))}
            </div>
          )}
        </section>
      )}
      {!groups.size && (
        <div role="status" className="py-3 text-sm text-ink-muted">
          <p className="m-0">
            {query
              ? 'No parameters match your search.'
              : focusOnly
                ? 'No required, invalid, or set parameters yet.'
                : 'Show hidden parameters to see more.'}
          </p>
          {!query && focusOnly && (
            <Button type="button" size="sm" variant="secondary" className="mt-2" onClick={onShowAllEditable}>
              Show all editable parameters
            </Button>
          )}
        </div>
      )}
      {[...groups].map(([group, entries]) => {
        const groupAttention = entries.filter(entry => entry.needsAttention).length;
        const groupRequired = entries.filter(entry => entry.isRequired && !entry.needsAttention).length;
        const groupSet = entries.filter(entry => entry.isConfigured && !entry.needsAttention).length;
        return (
          <details key={`${group}-${query}`} open className="border-b border-border-hairline last:border-0">
            <summary className="flex flex-wrap items-center gap-x-2 gap-y-0.5 py-2 text-sm font-semibold text-ink [overflow-wrap:anywhere]">
              <span>{group}</span>
              <span className="font-mono text-xs font-normal text-ink-muted">{entries.length}</span>
              {groupAttention > 0 && (
                <span className="text-xs font-medium text-status-failed">· {groupAttention} attention</span>
              )}
              {groupRequired > 0 && (
                <span className="text-xs font-medium text-ink-muted">· {groupRequired} required</span>
              )}
              {groupSet > 0 && (
                <span className="text-xs font-medium text-status-cached">· {groupSet} set</span>
              )}
            </summary>
            <ul className="m-0 list-none divide-y divide-border-hairline p-0">
              {entries.map(entry => {
                const {
                  item, editable, isRequired, hasValue, currentValue, hasDefault,
                  defaultValue, hasInvalidInput, isSchemaInvalid, state, needsAttention,
                  isConfigured, examples, constraints,
                } = entry;
                const { name, status, hidden, choices, details } = item;
                const field = schema.properties?.[name];
                const listed = editable && isPlainObject(field)
                  ? choices?.filter(choice => !rjsfValidator.isValid(field, choice, schema))
                  : choices;
                const badge = STATE_BADGES[state];
                const badgeLabel = state === 'invalid' && hasInvalidInput ? 'Invalid input' : badge.label;
                const showReset = editable && isConfigured && hasDefault && (!isRequired || !deepEquals(currentValue, defaultValue) || hasInvalidInput);
                const showClear = editable && isConfigured && !showReset && (!isRequired || !hasDefault);
                const showUseDefault = editable && isRequired && !hasValue && !hasInvalidInput && hasDefault;
                const showRemoveReadonly = !editable && hasValue;
                const rowTone = needsAttention
                  ? 'border-l-2 border-status-failed pl-2.5'
                  : isConfigured
                    ? 'border-l-2 border-status-cached pl-2.5'
                    : '';

                return (
                  <li
                    key={name}
                    data-catalog-param={name}
                    className={`py-2.5 text-xs text-ink-muted [overflow-wrap:anywhere] ${rowTone}`}
                  >
                    <div className="flex flex-wrap items-center justify-between gap-x-3 gap-y-1.5">
                      <div className="flex min-w-0 flex-wrap items-center gap-x-2.5 gap-y-1">
                        {(!editable || !!details?.title) && <code className="text-ink">--{name}</code>}
                        {isRequired && state !== 'missing_required' && (
                          <span className="rounded bg-surface-inset px-1.5 py-0.5 font-medium text-ink">Required</span>
                        )}
                        {(editable || state === 'readonly_override') && (
                          <span className={`inline-flex items-center gap-1 rounded px-1.5 py-0.5 font-medium ${badge.className}`}>
                            <StateGlyph icon={badge.icon} />
                            {badgeLabel}
                          </span>
                        )}
                        {hidden && <span>Hidden upstream</span>}
                        {hasDefault && (
                          <span>Default <code>{JSON.stringify(defaultValue)}</code></span>
                        )}
                        {constraints.map(hint => <span key={hint}>{hint}</span>)}
                        {status !== 'editable' && <span>{parameterReasons[status]}</span>}
                      </div>
                      <div className="flex flex-wrap items-center gap-1.5">
                        {showUseDefault && (
                          <Button
                            type="button"
                            size="sm"
                            variant="secondary"
                            disabled={disabled}
                            aria-label={`Use default for ${name}`}
                            onClick={() => onUpdateField(name, defaultValue, true, true)}
                          >
                            Use default
                          </Button>
                        )}
                        {showReset && (
                          <Button
                            type="button"
                            size="sm"
                            variant="ghost"
                            disabled={disabled}
                            aria-label={`Reset ${name} to default`}
                            onClick={() => onUpdateField(name, isRequired ? defaultValue : undefined, true, true)}
                          >
                            <RotateCcw aria-hidden="true" size={12} /> Reset to default
                          </Button>
                        )}
                        {showClear && (
                          <Button
                            type="button"
                            size="sm"
                            variant="ghost"
                            disabled={disabled}
                            aria-label={`Clear ${name}`}
                            onClick={() => onUpdateField(name, undefined, true, true)}
                          >
                            <X aria-hidden="true" size={12} /> Clear
                          </Button>
                        )}
                        {showRemoveReadonly && (
                          <Button
                            type="button"
                            size="sm"
                            variant="ghost"
                            disabled={disabled}
                            aria-label={`Remove ${name} override`}
                            onClick={() => onUpdateField(name, undefined, true, true)}
                          >
                            <X aria-hidden="true" size={12} /> Remove override
                          </Button>
                        )}
                      </div>
                    </div>
                    {editable && (
                      <CatalogRowInputScope
                        name={name}
                        schema={schema}
                        fieldSchema={schema.properties?.[name]}
                        fieldValue={currentValue}
                        rowOwnedInputs={rowInvalidInputs?.get(name)}
                        unownedInvalidInputs={fallbackInputs}
                        onSetInvalidInput={onSetInvalidInput}
                      >
                        <div key={resetCounts[name] ?? 0} className="mt-1">
                          {controls.get(name)}
                        </div>
                      </CatalogRowInputScope>
                    )}
                    {!editable && hasValue && (
                      <p className="mb-0 mt-1 text-xs text-status-failed">
                        Saved value <code>{formatCatalogValue(currentValue)}</code> is controlled by this Pack and cannot be edited here.
                      </p>
                    )}
                    {editable && hasValue && !hasInvalidInput && isSchemaInvalid && (
                      <p className="mb-0 mt-1 text-xs text-status-failed">
                        Saved value <code>{formatCatalogValue(currentValue)}</code> does not match the current Pack constraints.
                      </p>
                    )}
                    {editable && isRequired && !hasValue && !hasInvalidInput && (
                      <p className="mb-0 mt-1 text-xs text-status-failed">
                        Required by this Pack before preparing a run.
                      </p>
                    )}
                    {examples.length > 0 && (
                      <div className="mt-1.5 flex flex-wrap items-center gap-1.5">
                        <span>Examples</span>
                        {examples.map(example => (
                          <Button
                            key={JSON.stringify(example)}
                            type="button"
                            size="sm"
                            variant="secondary"
                            disabled={disabled}
                            aria-pressed={hasValue && deepEquals(currentValue, example)}
                            onClick={() => onUpdateField(name, example, true)}
                          >
                            {typeof example === 'string' ? example : JSON.stringify(example)}
                          </Button>
                        ))}
                      </div>
                    )}
                    {!!listed?.length && (
                      <div className="mt-1 flex flex-wrap items-baseline gap-x-2 gap-y-1">
                        <span>{editable ? 'Excluded by this Pack' : 'Upstream choices'}</span>
                        {listed.map(choice => <code key={choice} className="rounded bg-surface-inset px-1 text-ink">{choice}</code>)}
                      </div>
                    )}
                  </li>
                );
              })}
            </ul>
          </details>
        );
      })}
    </>
  );
}
