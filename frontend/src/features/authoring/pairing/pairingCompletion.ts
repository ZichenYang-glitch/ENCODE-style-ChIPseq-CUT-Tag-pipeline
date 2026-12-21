import type { RJSFSchema } from '@rjsf/utils';
import type { PairingProposal } from '../../../api/generated/models';
import { listCompatibleReferenceProfiles } from '../../../api/generated/workflows/workflows';
import type { RawValidationError } from '../../../contracts/cspSafeValidator';
import { isPlainObject } from '../../../contracts/jsonSafety';
import { PLATFORM_AUTHORING_LIMITS, rjsfValidator, type SampleColumn } from '../../../contracts/schemaContract';
import type { DraftSampleRow } from '../../../contracts/types';
import { isSampleCellSafe, normalizeSampleRows } from '../../../domain/samples/sampleValidation';

export interface CompatibleReferenceItem {
  reference_profile_revision_id: string;
  name: string;
  ready: boolean;
}

export type ReferenceLookupState =
  | { status: 'idle' }
  | { status: 'loading' }
  | { status: 'ready_single'; profile: CompatibleReferenceItem; unavailableCount: number }
  | { status: 'ready_multiple'; profiles: CompatibleReferenceItem[]; hasMore: boolean; unavailableCount: number }
  | { status: 'none_available'; unavailableCount: number }
  | { status: 'error' };

export type CompletionFieldKind =
  | 'declared_default'
  | 'auto_detect'
  | 'single_reference'
  | 'local_id'
  | 'loading_reference'
  | 'needs_choice'
  | 'none_available'
  | 'ref_error'
  | 'needs_explicit'
  | 'needs_input';

export interface CompletionField {
  key: string;
  label: string;
  column: SampleColumn;
  kind: CompletionFieldKind;
  badge: string;
  suggestedValue: string | null;
  inputMode: 'text' | 'select' | 'readonly_note';
  options?: string[];
  optionLabels?: Record<string, string>;
  hint: string;
  required: boolean;
}

export interface PairingCompletionPlan {
  eligible: boolean;
  reason?: string;
  targetRowId?: string | null;
  fields: CompletionField[];
}

const LOCAL_LIBRARY_CANDIDATES = ['local-lib-1', 'lib-1', 'lib1', 'L1'];
const LOCAL_LANE_CANDIDATES = ['local-lane-1', 'lane-1', 'lane1', 'L1'];
const MAX_REFERENCE_PAGES = 50;

function isPublicLabel(value: unknown): value is string {
  return typeof value === 'string' && value.trim() !== '' && !/[\\/]/.test(value);
}

export async function fetchCompatibleReferenceSummary(
  workflowId: string,
  signal?: AbortSignal,
): Promise<ReferenceLookupState> {
  const readyProfiles: CompatibleReferenceItem[] = [];
  let unavailableCount = 0;
  const seenRevisions = new Set<string>();
  const seenCursors = new Set<string>();
  let cursor: string | undefined;

  try {
    for (let pageIndex = 0; pageIndex < MAX_REFERENCE_PAGES; pageIndex += 1) {
      const page = await listCompatibleReferenceProfiles(
        encodeURIComponent(workflowId),
        cursor ? { cursor } : undefined,
        { signal },
      );
      if (!Array.isArray(page.profiles)) return { status: 'error' };
      for (const profile of page.profiles) {
        if (
          !profile ||
          !isPublicLabel(profile.name) ||
          !isPublicLabel(profile.reference_profile_revision_id) ||
          typeof profile.ready !== 'boolean' ||
          seenRevisions.has(profile.reference_profile_revision_id)
        ) {
          return { status: 'error' };
        }
        seenRevisions.add(profile.reference_profile_revision_id);
        if (profile.ready) readyProfiles.push(profile);
        else unavailableCount += 1;
      }

      const nextCursor = page.next_cursor;
      const hasNext = page.complete === false && typeof nextCursor === 'string' && nextCursor.trim() !== '';
      if (nextCursor != null && typeof nextCursor !== 'string') return { status: 'error' };
      if (readyProfiles.length >= 2) {
        return {
          status: 'ready_multiple',
          profiles: readyProfiles,
          hasMore: hasNext || page.complete === false,
          unavailableCount,
        };
      }
      if (!hasNext) {
        if (readyProfiles.length === 1) {
          return { status: 'ready_single', profile: readyProfiles[0], unavailableCount };
        }
        return { status: 'none_available', unavailableCount };
      }
      if (seenCursors.has(nextCursor)) return { status: 'error' };
      seenCursors.add(nextCursor);
      cursor = nextCursor;
    }
    return readyProfiles.length >= 2
      ? { status: 'ready_multiple', profiles: readyProfiles, hasMore: true, unavailableCount }
      : { status: 'error' };
  } catch (error) {
    if (error instanceof DOMException && error.name === 'AbortError') throw error;
    if (signal?.aborted) throw new DOMException('Aborted', 'AbortError');
    return { status: 'error' };
  }
}

function columnPropertySchema(sampleSchema: RJSFSchema | undefined, key: string): RJSFSchema | undefined {
  if (!sampleSchema || !isPlainObject(sampleSchema.items) || !isPlainObject(sampleSchema.items.properties)) {
    return undefined;
  }
  const prop = sampleSchema.items.properties[key];
  if (!isPlainObject(prop)) return undefined;
  return isPlainObject(sampleSchema.$defs) ? { ...prop, $defs: sampleSchema.$defs } as RJSFSchema : prop as RJSFSchema;
}

export function validateCompletionCell(
  column: SampleColumn,
  sampleSchema: RJSFSchema | undefined,
  value: string,
  maxCellLength = PLATFORM_AUTHORING_LIMITS.max_sample_cell_length,
): { ok: true } | { ok: false; message: string; details?: string } {
  const fieldName = column.label !== column.key ? `${column.label} (${column.key})` : column.key;
  if (/[/\\\0\r\n]/.test(value)) {
    return { ok: false, message: `${fieldName} cannot contain slashes, tabs, line breaks, or NUL characters.` };
  }
  if (!isSampleCellSafe(value, maxCellLength)) {
    return { ok: false, message: `${fieldName} exceeds the allowed cell value limits.` };
  }
  const normalized = normalizeSampleRows([{ row_id: 'preview', cells: { [column.key]: value } }], [column], maxCellLength);
  if (!normalized.ok) {
    return { ok: false, message: normalized.issue.message };
  }
  const fieldSchema = columnPropertySchema(sampleSchema, column.key);
  if (!fieldSchema) return { ok: true };
  const typedValue = normalized.samples[0]?.[column.key] ?? value;
  const result = rjsfValidator.rawValidation<RawValidationError>(fieldSchema, typedValue);
  if (result.validationError) {
    return { ok: false, message: `${fieldName} could not be checked against the workflow schema.` };
  }
  const firstError = result.errors?.[0];
  if (!firstError) return { ok: true };
  if (firstError.keyword === 'pattern') {
    const pattern = typeof firstError.params.pattern === 'string' ? firstError.params.pattern : undefined;
    return {
      ok: false,
      message: `${fieldName} has an unsupported format.`,
      ...(pattern ? { details: `Pattern: ${pattern}` } : {}),
    };
  }
  if (firstError.keyword === 'enum') {
    const allowed = Array.isArray(firstError.params.allowedValues)
      ? firstError.params.allowedValues.map(String)
      : column.enumValues ?? [];
    return {
      ok: false,
      message: allowed.length
        ? `${fieldName} must be one of: ${allowed.join(', ')}.`
        : `${fieldName} must be one of the allowed options.`,
    };
  }
  return { ok: false, message: `${fieldName} ${firstError.message}.` };
}

function firstValidCandidate(
  column: SampleColumn,
  sampleSchema: RJSFSchema | undefined,
  candidates: readonly string[],
  maxCellLength: number,
): string | null {
  for (const candidate of candidates) {
    if (validateCompletionCell(column, sampleSchema, candidate, maxCellLength).ok) {
      return candidate;
    }
  }
  return null;
}

export function entryHasPathFiles(
  entry: PairingProposal['entries'][number],
  sampleColumns: readonly SampleColumn[],
): boolean {
  if (sampleColumns.some((col) => col.key === 'fastq_1') && !entry.cells.fastq_1) return false;
  if (entry.cells.layout === 'PE' && sampleColumns.some((col) => col.key === 'fastq_2') && !entry.cells.fastq_2) {
    return false;
  }
  for (const col of sampleColumns) {
    if (col.isPath && col.key !== 'fastq_1' && col.key !== 'fastq_2' && col.required && !entry.cells[col.key]) {
      return false;
    }
  }
  return true;
}

export function needsReferenceResolution(
  proposal: PairingProposal | undefined,
  sampleColumns: readonly SampleColumn[] | undefined,
  existingRows: readonly DraftSampleRow[] = [],
): boolean {
  if (!proposal || !sampleColumns?.length) return false;
  if (proposal.entries.length !== 1 || proposal.issues.length > 0) return false;
  const entry = proposal.entries[0];
  if (!entryHasPathFiles(entry, sampleColumns)) return false;
  const refColumn = sampleColumns.find((col) => col.key === 'reference_id' && !col.readOnly);
  if (!refColumn) return false;
  const existingRow = entry.operation === 'replace' && entry.row_id
    ? existingRows.find((row) => row.row_id === entry.row_id)
    : undefined;
  const currentValue = entry.cells.reference_id ?? existingRow?.cells.reference_id ?? '';
  return currentValue === '';
}

export function buildPairingCompletionPlan({
  proposal,
  sampleColumns,
  sampleSchema,
  existingRows = [],
  referenceState,
  maxCellLength = PLATFORM_AUTHORING_LIMITS.max_sample_cell_length,
}: {
  proposal: PairingProposal | undefined;
  sampleColumns: readonly SampleColumn[] | undefined;
  sampleSchema?: RJSFSchema;
  existingRows?: readonly DraftSampleRow[];
  referenceState: ReferenceLookupState;
  maxCellLength?: number;
}): PairingCompletionPlan {
  if (!proposal || !sampleColumns?.length) return { eligible: false, fields: [] };
  if (proposal.issues.length > 0) return { eligible: false, fields: [] };
  if (proposal.entries.length > 1) {
    return {
      eligible: false,
      reason: sampleColumns.some((col) => col.isPath && col.key !== 'fastq_1' && col.key !== 'fastq_2')
        ? 'Check each sample in the table after adding the files.'
        : 'Multiple paired records in this scan — library, lane, and per-record metadata stay explicit in the sample table after confirming pairs.',
      fields: [],
    };
  }
  if (proposal.entries.length === 0) return { eligible: false, fields: [] };

  const entry = proposal.entries[0];
  if (!entryHasPathFiles(entry, sampleColumns)) {
    return { eligible: false, fields: [] };
  }

  const existingTargetRow = entry.operation === 'replace' && entry.row_id
    ? existingRows.find((row) => row.row_id === entry.row_id)
    : undefined;
  const isFirstSingleRecord = existingRows.length === 0 && entry.operation === 'add';
  const fields: CompletionField[] = [];

  for (const column of sampleColumns) {
    if (column.readOnly) continue;
    const currentValue = entry.cells[column.key] ?? existingTargetRow?.cells[column.key] ?? '';
    if (currentValue !== '') continue;

    const label = column.label !== column.key ? `${column.label} (${column.key})` : column.key;

    // Reference revisions must always be grounded in the site's compatible ready list,
    // never suggested directly from schema defaults.
    if (column.key === 'reference_id') {
      if (referenceState.status === 'loading' || referenceState.status === 'idle') {
        fields.push({
          key: column.key,
          label,
          column,
          kind: 'loading_reference',
          badge: 'Checking…',
          suggestedValue: null,
          inputMode: 'readonly_note',
          hint: 'Checking authorized, available references for this workflow…',
          required: column.required,
        });
      } else if (referenceState.status === 'ready_single') {
        const rev = referenceState.profile.reference_profile_revision_id;
        if (validateCompletionCell(column, sampleSchema, rev, maxCellLength).ok) {
          const unavailableNote = referenceState.unavailableCount > 0
            ? ` (${referenceState.unavailableCount} unavailable)`
            : '';
          fields.push({
            key: column.key,
            label,
            column,
            kind: 'single_reference',
            badge: 'Single available reference',
            suggestedValue: rev,
            inputMode: 'text',
            hint: `Only compatible ready reference on this site: ${referenceState.profile.name}${unavailableNote}. Edit or skip if needed.`,
            required: column.required,
          });
        } else {
          fields.push({
            key: column.key,
            label,
            column,
            kind: 'needs_input',
            badge: 'Needs choice',
            suggestedValue: null,
            inputMode: 'readonly_note',
            hint: 'Available reference revision did not match this column schema. Choose reference_id in the sample table.',
            required: column.required,
          });
        }
      } else if (referenceState.status === 'ready_multiple') {
        fields.push({
          key: column.key,
          label,
          column,
          kind: 'needs_choice',
          badge: 'Multiple available',
          suggestedValue: null,
          inputMode: 'select',
          options: referenceState.profiles.map((profile) => profile.reference_profile_revision_id),
          optionLabels: Object.fromEntries(
            referenceState.profiles.map((profile) => [
              profile.reference_profile_revision_id,
              `${profile.name} · ${profile.reference_profile_revision_id}`,
            ]),
          ),
          hint: `${referenceState.profiles.length}${referenceState.hasMore ? '+' : ''} compatible ready references are available. Choose one now or pick via Choose reference in the sample table.`,
          required: column.required,
        });
      } else if (referenceState.status === 'none_available') {
        fields.push({
          key: column.key,
          label,
          column,
          kind: 'none_available',
          badge: 'None available',
          suggestedValue: null,
          inputMode: 'readonly_note',
          hint: 'No authorized, available reference for this workflow on this site yet. Leave blank now, register or enable one on the host, or fill reference_id later in the sample table.',
          required: column.required,
        });
      } else {
        fields.push({
          key: column.key,
          label,
          column,
          kind: 'ref_error',
          badge: 'Unavailable',
          suggestedValue: null,
          inputMode: 'readonly_note',
          hint: 'Could not check site references right now. Apply pairs now and select reference_id later in the sample table.',
          required: column.required,
        });
      }
      continue;
    }

    if (column.defaultValue !== '' && validateCompletionCell(column, sampleSchema, column.defaultValue, maxCellLength).ok) {
      fields.push({
        key: column.key,
        label,
        column,
        kind: 'declared_default',
        badge: 'Declared default',
        suggestedValue: column.defaultValue,
        inputMode: column.enumValues ? 'select' : 'text',
        options: column.enumValues ?? undefined,
        hint: 'Uses the default option declared by this workflow. You can change or skip it.',
        required: column.required,
      });
      continue;
    }

    if (column.key === 'strandedness') {
      if (column.enumValues?.includes('auto') && validateCompletionCell(column, sampleSchema, 'auto', maxCellLength).ok) {
        fields.push({
          key: column.key,
          label,
          column,
          kind: 'auto_detect',
          badge: 'Auto-detect (auto)',
          suggestedValue: 'auto',
          inputMode: 'select',
          options: column.enumValues,
          hint: 'Supported auto-detection option; actual strand direction (forward/reverse/unstranded) is not guessed.',
          required: column.required,
        });
      } else if (column.required || column.enumValues?.length) {
        fields.push({
          key: column.key,
          label,
          column,
          kind: 'needs_choice',
          badge: 'Needs choice',
          suggestedValue: null,
          inputMode: column.enumValues ? 'select' : 'text',
          options: column.enumValues ?? undefined,
          hint: column.enumValues
            ? 'No default or auto option is declared. Choose a strand direction or fill it later in the sample table.'
            : 'No default option is declared. Enter strandedness or fill it later in the sample table.',
          required: column.required,
        });
      }
      continue;
    }

    if (column.key === 'library_id' || column.key === 'lane_id') {
      if (isFirstSingleRecord && !column.enumValues) {
        const candidates = column.key === 'library_id' ? LOCAL_LIBRARY_CANDIDATES : LOCAL_LANE_CANDIDATES;
        const suggested = firstValidCandidate(column, sampleSchema, candidates, maxCellLength);
        if (suggested) {
          fields.push({
            key: column.key,
            label,
            column,
            kind: 'local_id',
            badge: 'Local ID · editable',
            suggestedValue: suggested,
            inputMode: 'text',
            hint: column.key === 'library_id'
              ? 'Local placeholder library ID for this first single-record draft (not from sequencer headers). Edit or skip.'
              : 'Local placeholder lane ID for this first single-record draft (not from sequencer headers). Edit or skip.',
            required: column.required,
          });
          continue;
        }
      }
      if (column.required) {
        fields.push({
          key: column.key,
          label,
          column,
          kind: 'needs_explicit',
          badge: 'Needs explicit ID',
          suggestedValue: null,
          inputMode: column.enumValues ? 'select' : existingRows.length > 0 ? 'readonly_note' : 'text',
          options: column.enumValues ?? undefined,
          hint: existingRows.length > 0
            ? `This draft already has ${existingRows.length} ${existingRows.length === 1 ? 'record' : 'records'}. Enter ${column.key} explicitly in the sample table so library and lane relationships are not inferred.`
            : `Enter an explicit ${column.key} here or fill it later in the sample table.`,
          required: column.required,
        });
      }
      continue;
    }

    if (column.required) {
      fields.push({
        key: column.key,
        label,
        column,
        kind: column.enumValues ? 'needs_choice' : 'needs_input',
        badge: column.enumValues ? 'Needs choice' : 'Needs input',
        suggestedValue: null,
        inputMode: column.enumValues ? 'select' : 'text',
        options: column.enumValues ?? undefined,
        hint: column.enumValues
          ? 'Required by this workflow; no generic default applies. Choose an option or fill it later in the sample table.'
          : column.description
            ? `${column.description} Enter a value or fill it later in the sample table.`
            : 'Required by this workflow; no generic default applies. Enter a value or fill it later in the sample table.',
        required: column.required,
      });
    }
  }

  return {
    eligible: true,
    targetRowId: entry.row_id,
    fields,
  };
}
