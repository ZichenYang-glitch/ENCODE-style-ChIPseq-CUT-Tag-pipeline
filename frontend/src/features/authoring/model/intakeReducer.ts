import { isJsonValue, isPlainObject } from '../../../contracts/jsonSafety';
import type { DraftSampleRow, JsonObject, JsonValue } from '../../../contracts/types';
import { validAnnotations } from '../../../domain/samples/sampleDetails';
import { isSampleCellSafe } from '../../../domain/samples/sampleValidation';

export interface PairingConfirmation {
  scan_id: string;
  pairing_proposal_id: string;
  confirmed_at: string;
  proposal_digest: string;
}

export interface IntakeState {
  config: JsonObject;
  options: JsonObject;
  rows: DraftSampleRow[];
  pairing_confirmation: PairingConfirmation | null;
}

export type IntakeCommand =
  | { type: 'set_config'; path: string[]; value: JsonValue }
  | { type: 'set_cell'; row_id: string; column: string; value: string }
  | { type: 'add_rows'; rows: DraftSampleRow[] }
  | { type: 'remove_rows'; row_ids: string[] }
  | { type: 'apply_pairing'; pairing_proposal_id: string; proposal_digest: string }
  | { type: 'clear_conditional'; controller_path: string[]; confirmed: true };

function setAtPath(document: JsonObject, path: string[], value: JsonValue): JsonObject {
  if (path.length === 0 || path.some((segment) => ['__proto__', 'prototype', 'constructor'].includes(segment))) {
    return document;
  }
  const result = structuredClone(document);
  let node: Record<string, JsonValue> = result;
  for (const segment of path.slice(0, -1)) {
    const child = node[segment];
    if (!isPlainObject(child)) node[segment] = {};
    node = node[segment] as Record<string, JsonValue>;
  }
  node[path[path.length - 1]] = value;
  return result;
}

function clearAtPath(document: JsonObject, path: string[]): JsonObject {
  if (path.length === 0) return document;
  const result = structuredClone(document);
  let node: Record<string, JsonValue> = result;
  for (const segment of path.slice(0, -1)) {
    if (!isPlainObject(node[segment])) return document;
    node = node[segment] as Record<string, JsonValue>;
  }
  delete node[path[path.length - 1]];
  return result;
}

const PAIRING_IDENTITY_COLUMNS = new Set([
  'sample',
  'sample_id',
  'library_id',
  'lane_id',
  'layout',
  'fastq_1',
  'fastq_2',
]);

export function applyIntakeCommand(
  state: IntakeState,
  command: IntakeCommand,
  pathColumns?: readonly string[],
): IntakeState {
  switch (command.type) {
    case 'set_config':
      return { ...state, config: setAtPath(state.config, command.path, command.value) };
    case 'set_cell': {
      let preservesPairing = Boolean(state.pairing_confirmation);
      const isPathColumn = command.column === 'fastq_1' || command.column === 'fastq_2' || Boolean(pathColumns?.includes(command.column));
      const rows = state.rows.map((row) => {
        if (row.row_id !== command.row_id) return row;
        const prevValue = row.cells[command.column] ?? '';
        if (
          prevValue !== command.value &&
          (isPathColumn || (PAIRING_IDENTITY_COLUMNS.has(command.column) && prevValue !== ''))
        ) {
          preservesPairing = false;
        }
        return { ...row, cells: { ...row.cells, [command.column]: command.value } };
      });
      return {
        ...state,
        rows,
        pairing_confirmation: preservesPairing ? state.pairing_confirmation : null,
      };
    }
    case 'add_rows':
      return { ...state, rows: [...state.rows, ...structuredClone(command.rows)] };
    case 'remove_rows': {
      const removed = new Set(command.row_ids);
      return { ...state, rows: state.rows.filter((row) => !removed.has(row.row_id)), pairing_confirmation: null };
    }
    case 'apply_pairing':
      return state;
    case 'clear_conditional':
      return { ...state, config: clearAtPath(state.config, command.controller_path) };
  }
}

function hasOnlyKeys(value: Record<string, unknown>, allowed: string[]): boolean {
  return Object.keys(value).every((key) => allowed.includes(key));
}

// Match the Go draft transport before applying any command to the preview.
// A later edit can repair a schema requirement, but cannot repair an invalid
// wire value. Go's cellValue counts UTF-8 bytes, not JS string length.
const utf8 = new TextEncoder();
const reservedFields = new Set(['__proto__', 'prototype', 'constructor', 'issues', 'revision', 'base_revision',
  'snapshot_id', 'run_id', 'contract_sha256', 'file_ref', 'confirmed']);

export function isPatchIdentifier(value: unknown): value is string {
  return typeof value === 'string' && /^[A-Za-z0-9][A-Za-z0-9_.-]{0,127}$/.test(value);
}

function writableField(value: unknown) {
  return isPatchIdentifier(value) && !reservedFields.has(value);
}

function transportString(value: unknown): value is string {
  return typeof value === 'string' && !/[/\\\0\r\n]/.test(value) && utf8.encode(value).byteLength <= 4096;
}

export function areDraftRowsSafe(rows: unknown, maxCellLength: number, source: 'import' | 'agent'): boolean {
  return Array.isArray(rows) && rows.every((row) => isPlainObject(row) &&
    hasOnlyKeys(row, ['row_id', 'cells', 'annotations']) && typeof row.row_id === 'string' && isPlainObject(row.cells) &&
    (!('annotations' in row) || (source === 'import' && validAnnotations(row.annotations))) &&
    Object.entries(row.cells).every(([key, cell]) => writableField(key) && transportString(cell) && isSampleCellSafe(cell, maxCellLength)));
}

export function isAgentCommandSafe(value: unknown, maxCellLength = 4096): value is Exclude<IntakeCommand, { type: 'clear_conditional' }> {
  if (!isPlainObject(value) || typeof value.type !== 'string') return false;
  if (value.type === 'clear_conditional' || 'confirmed' in value) return false;
  if (value.type === 'set_config') {
    return hasOnlyKeys(value, ['type', 'path', 'value']) &&
      Array.isArray(value.path) && value.path.length > 0 && value.path.length <= 8 && value.path.every(writableField) &&
      (transportString(value.value) || typeof value.value === 'boolean' || (typeof value.value === 'number' && isJsonValue(value.value)));
  }
  if (value.type === 'set_cell') {
    return hasOnlyKeys(value, ['type', 'row_id', 'column', 'value']) &&
      isPatchIdentifier(value.row_id) && writableField(value.column) &&
      transportString(value.value) && isSampleCellSafe(value.value, maxCellLength);
  }
  if (value.type === 'add_rows') {
    return hasOnlyKeys(value, ['type', 'rows']) && areDraftRowsSafe(value.rows, maxCellLength, 'agent');
  }
  if (value.type === 'remove_rows') {
    return hasOnlyKeys(value, ['type', 'row_ids']) && Array.isArray(value.row_ids) && value.row_ids.every(isPatchIdentifier);
  }
  return value.type === 'apply_pairing' && hasOnlyKeys(value, ['type', 'pairing_proposal_id', 'proposal_digest']) &&
    isPatchIdentifier(value.pairing_proposal_id) && typeof value.proposal_digest === 'string' && /^[0-9a-f]{64}$/.test(value.proposal_digest);
}
