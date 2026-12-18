import { deepEquals, type RJSFSchema } from '@rjsf/utils';
import type { IntakeDraftWorkbenchV1, Issue } from '../../../api/generated/models';
import type { RawValidationError } from '../../../contracts/cspSafeValidator';
import { buildDraftReview, type DraftReviewResult, type InvalidInput } from '../../../contracts/draft';
import { isPlainObject } from '../../../contracts/jsonSafety';
import { readParameterCatalog } from '../../../contracts/parameterCatalog';
import { createDefaultObject, parameterDetails, rjsfValidator, type WorkbenchSchema } from '../../../contracts/schemaContract';
import { collectVisibleConfigPaths } from '../../../contracts/sectionSwitches';
import type { DraftSampleRow, JsonObject, JsonValue, SampleTransportRow } from '../../../contracts/types';
import { buildPatchReview, validateIntakePatch, type PatchValidation } from './intakePatch';
import { applyIntakeCommand, areDraftRowsSafe, type IntakeState } from './intakeReducer';

function schemaIssues(scope: 'config' | 'options' | 'samples', schema: RJSFSchema, value: unknown): Issue[] {
  const result = rjsfValidator.rawValidation<RawValidationError>(schema, value);
  if (result.validationError) {
    return [{ severity: 'error', path: scope, code: 'SCHEMA_ERROR', message: `Could not check ${scope}.` }];
  }
  return (result.errors ?? []).map(({ instancePath, params, message, keyword }) => {
    const parts = instancePath.split('/').slice(1).map((key) => key.replace(/~1/g, '/').replace(/~0/g, '~'));
    if (typeof params.missingProperty === 'string') parts.push(params.missingProperty);
    const record = scope === 'samples' ? parts.shift() : undefined;
    const section = record === undefined ? scope : `samples[${record}]`;
    const path = [section, ...parts].join('.');
    const label = record === undefined ? path : `Record ${Number(record) + 1}${parts.length ? ` · ${parts.join('.')}` : ''}`;
    return { severity: 'error', path, code: keyword, message: `${label} ${message}.` };
  });
}

// The Pack checks file names. A confirmed draft and its validation request
// carry opaque handles instead. Resolve only the original cells for this check.
function schemaSamples(samples: SampleTransportRow[], rows: DraftSampleRow[], draft: IntakeDraftWorkbenchV1) {
  const bindings = draft.intake.bindings;
  if (!draft.pairing_confirmation || !Array.isArray(bindings)) return samples;
  const paths = new Map<string, string>();
  for (const binding of bindings) {
    if (isPlainObject(binding) && binding.kind === 'local' &&
        typeof binding.id === 'string' && typeof binding.relative_path === 'string') {
      paths.set(binding.id, binding.relative_path);
    }
  }
  const saved = new Map(draft.sample_rows.map(row => [row.row_id, row.cells]));
  return samples.map((sample, i) => {
    const original = saved.get(rows[i].row_id);
    const copy = { ...sample };
    for (const key of ['fastq_1', 'fastq_2']) {
      const id = sample[key];
      if (typeof id === 'string' && original?.[key] === id) copy[key] = paths.get(id) ?? id;
    }
    return copy;
  });
}

export function draftFeedback(schema: WorkbenchSchema, state: IntakeState, review: DraftReviewResult, draft: IntakeDraftWorkbenchV1) {
  const issues = [
    ...schemaIssues('config', schema.configSchema, state.config),
    ...schemaIssues('options', schema.optionSchema, state.options),
  ];
  if (review.ok) {
    if (state.rows.length > 0) {
      const samples = schemaSamples(review.payload.samples, state.rows, draft);
      issues.push(...schemaIssues('samples', schema.sampleSchema, samples));
    }
  } else if (review.code === 'DRAFT_SAMPLE_INVALID') {
    const { row, column, code } = review.issue;
    issues.push({ severity: 'error', code, path: `samples[${row - 1}].${column}`, message: review.message });
  } else {
    issues.push({ severity: 'error', code: review.code, message: review.message });
  }
  return issues;
}

// A bound file can stay in its original cell, but cannot follow a sample
// name into a new row. TSV imports always supply fresh rows.
function copiedFileIssue(rows: DraftSampleRow[], bindings: unknown, original?: DraftSampleRow[]) {
  if (rows === original || !Array.isArray(bindings) || !bindings.length) return;
  const handles = new Set(bindings.filter(isPlainObject).map(binding => binding.id));
  const prior = new Map(original?.map(row => [row.row_id, row.cells]));
  for (const { row_id, cells } of rows) {
    const before = prior.get(row_id);
    if (before === cells) continue;
    if (Object.entries(cells).some(([key, value]) => handles.has(value) && value !== before?.[key])) {
      return 'This table reuses a file from the current draft. Scan and confirm files for the new records instead.';
    }
  }
}

export function recordImportIssue(
  schema: WorkbenchSchema, state: IntakeState, rows: DraftSampleRow[], replace: boolean, bindings: unknown,
) {
  const { max_request_bytes, max_sample_cell_length } = schema.limits;
  if (!areDraftRowsSafe(rows, max_sample_cell_length)) {
    return 'Check the table for file paths, reserved columns or oversized values.';
  }
  const copied = copiedFileIssue(rows, bindings);
  if (copied) return copied;
  // An append is a partial batch. Existing edits and whole-table requirements
  // stay visible in the workbench without blocking a valid incoming row.
  const retainedBytes = !replace && state.rows.length ? new TextEncoder().encode(JSON.stringify(state.rows)).byteLength : 0;
  const review = buildDraftReview(state.config, rows, state.options, schema.sampleColumns, max_request_bytes - retainedBytes, max_sample_cell_length);
  if (!review.ok) return review.message;
  const { sampleSchema } = schema;
  const batch = replace ? sampleSchema : { type: 'array' as const, items: sampleSchema.items, $defs: sampleSchema.$defs };
  return schemaIssues('samples', batch, review.payload.samples)[0]?.message;
}

export type PatchReview = PatchValidation & { diff?: Omit<ReturnType<typeof buildPatchReview>, 'next'> };

// Validate the final draft, not each intermediate edit. A later command can
// supply a field required by an earlier one. Removing the last row must also
// respect minItems, even though the empty manual editor starts without errors.
export function reviewAgentPatch(
  input: unknown, draft: IntakeDraftWorkbenchV1, state: IntakeState, schema: WorkbenchSchema,
  mode: 'preview' | 'apply' = 'preview',
): PatchReview {
  const checked = validateIntakePatch(input, {
    draft_id: draft.draft_id, revision: draft.revision, contract_sha256: draft.contract_sha256,
    rows: state.rows, columns: schema.sampleColumns.map((column) => column.key),
    max_sample_cell_length: schema.limits.max_sample_cell_length,
    visible_config_paths: collectVisibleConfigPaths(schema.configSchema, state.config),
    allow_patch: true,
  });
  if (!checked.ok) return checked;
  const preview = mode === 'preview' ? buildPatchReview(checked.value.commands, state) : null;
  const next = preview?.next ?? checked.value.commands.reduce(applyIntakeCommand, state);
  const { max_sample_rows, max_request_bytes, max_sample_cell_length } = schema.limits;
  if (next.rows.length > max_sample_rows) {
    return { ok: false, code: 'PATCH_LIMIT_EXCEEDED', message: 'The proposal exceeds the workflow record limit.' };
  }
  const copied = copiedFileIssue(next.rows, draft.intake.bindings, state.rows);
  if (copied) return { ok: false, code: 'AGENT_COMMAND_FORBIDDEN', message: copied };
  const review = buildDraftReview(next.config, next.rows, next.options, schema.sampleColumns, max_request_bytes, max_sample_cell_length);
  if (!review.ok) return review;
  const issue = schemaIssues('config', schema.configSchema, next.config)[0] ??
    schemaIssues('options', schema.optionSchema, next.options)[0] ??
    schemaIssues('samples', schema.sampleSchema, schemaSamples(review.payload.samples, next.rows, draft))[0];
  if (issue) return { ok: false, code: 'PATCH_SCHEMA_INVALID', message: issue.message };
  if (!preview) return checked;
  const { next: _, ...diff } = preview;
  return { ...checked, diff };
}

export function intakeFeedback(draft: IntakeDraftWorkbenchV1): Issue[] {
  const { issues, bindings } = draft.intake;
  const feedback: Issue[] = [];
  if (Array.isArray(issues)) {
    for (const item of issues) {
      if (!isPlainObject(item) || typeof item.code !== 'string') continue;
      const path = typeof item.path === 'string' ? item.path.replace(/^(?:intake\.)?rows\[/, 'samples[') : null;
      const message = item.severity === 'needs_review' ? 'Confirmation required' : 'Check this input';
      feedback.push({
        code: item.code, path,
        severity: item.severity === 'warning' || item.severity === 'info' ? item.severity : 'error',
        message: typeof item.message === 'string' ? item.message : `${message} · ${item.code}`,
      });
    }
  }
  if (Array.isArray(bindings) && bindings.length && !draft.pairing_confirmation) {
    feedback.push({ severity: 'error', code: 'PAIRING_CONFIRMATION_REQUIRED', path: 'samples', message: 'Confirm file pairing before checking inputs.' });
  }
  return feedback;
}

function samePath(a: readonly string[], b: readonly string[]) {
  return a.length === b.length && a.every((part, i) => part === b[i]);
}

function hasPathPrefix(path: readonly string[], prefix: readonly string[]) {
  return path.length >= prefix.length && prefix.every((part, i) => path[i] === part);
}

// The last parseable edit may only be a prefix. Preserve saved values at
// invalid fields and keep the original text separately for manual recovery.
export function localDraftCopy(
  identity: IntakeDraftWorkbenchV1 | null,
  state: IntakeState,
  invalid: ReadonlyMap<string, InvalidInput>,
  invalidPaths?: ReadonlyMap<string, readonly string[]>,
) {
  if (!invalid.size) return { identity, workbench: state };
  const pathed: (readonly string[])[] = [];
  const unpathed = new Set<string>();
  for (const id of invalid.keys()) {
    const path = invalidPaths?.get(id);
    if (path?.length) pathed.push(path);
    else unpathed.add(id);
  }
  const isInvalidAt = (id: string, path: readonly string[]) =>
    unpathed.has(id) || pathed.some(item => samePath(item, path));
  const hasInvalidInside = (id: string, path: readonly string[]) =>
    unpathed.has(id) || pathed.some(item => hasPathPrefix(item, path));

  function restore(id: string, current: JsonValue, saved: JsonValue | undefined, path: readonly string[]): JsonValue | undefined {
    if (isInvalidAt(id, path)) return saved;
    if (Array.isArray(current)) {
      return current.map((item, i) =>
        restore(`${id}_${i}`, item, Array.isArray(saved) ? saved[i] : undefined, [...path, String(i)]) ?? null);
    }
    if (!isPlainObject(current)) return current;
    // Build RJSF ids from keys for unpathed entries; pathed entries resolve collisions directly.
    const previous = isPlainObject(saved) ? saved as JsonObject : {};
    const keys = new Set([
      ...Object.keys(current),
      ...Object.keys(previous).filter(key => hasInvalidInside(`${id}_${key}`, [...path, key])),
    ]);
    const entries = [...keys].flatMap(key => {
      const next = restore(`${id}_${key}`, current[key], previous[key], [...path, key]);
      return next === undefined ? [] : [[key, next] as const];
    });
    if (entries.length === 0 && Object.keys(current).length > 0 && !isPlainObject(saved)) {
      return undefined;
    }
    return Object.fromEntries(entries);
  }
  const workbench = {
    ...state,
    config: invalid.has('yaml') ? identity?.config ?? {} : restore('root', state.config, identity?.config, ['config']),
    options: restore('options', state.options, identity?.options, ['options']),
  };
  const invalid_inputs = Object.fromEntries([...invalid].map(([id, input]) => [id, input.text]));
  return { identity, workbench, invalid_inputs };
}

export function changedSettings(
  scope: 'config' | 'options',
  schema: RJSFSchema,
  value: JsonObject,
  invalid: ReadonlyMap<string, InvalidInput>,
  invalidPaths?: ReadonlyMap<string, readonly string[]>,
) {
  const unsaved = 'Invalid input (not saved)';
  if (scope === 'config' && invalid.has('yaml')) return [{ path: scope, label: 'YAML', value: unsaved }];
  const prefix = scope === 'config' ? 'root' : 'options';
  const unpathedIds: string[] = [];
  const pathedKeys = new Set<string>();
  for (const id of invalid.keys()) {
    const path = invalidPaths?.get(id);
    if (path?.length) {
      if (path[0] === scope && path[1]) pathedKeys.add(path[1]);
    } else {
      unpathedIds.push(id);
    }
  }
  const sparse = scope === 'config' && readParameterCatalog(schema) !== null;
  const defaults = sparse ? {} : createDefaultObject(schema);
  const keys = new Set([...Object.keys(value), ...Object.keys(defaults), ...Object.keys(schema.properties ?? {})]);
  return [...keys].flatMap((key) => {
    const id = `${prefix}_${key}`;
    const nested = isPlainObject(value[key]) || Array.isArray(value[key]);
    const blocked = pathedKeys.has(key) ||
      unpathedIds.includes(id) ||
      (nested && unpathedIds.some(field => field.startsWith(id + '_')));
    if (!blocked && (!Object.prototype.hasOwnProperty.call(value, key) || (!sparse && deepEquals(value[key], defaults[key])))) return [];
    const definition = sparse ? parameterDetails(schema, key) : schema.properties?.[key];
    const label = isPlainObject(definition) && typeof definition.title === 'string' ? definition.title : key;
    const explicitDefault = sparse && isPlainObject(definition) && deepEquals(value[key], definition.default);
    const text = JSON.stringify(value[key]) ?? 'Unset';
    return [{ path: `${scope}.${key}`, label, value: blocked ? unsaved : explicitDefault ? `${text} (explicit default)` : text }];
  });
}
