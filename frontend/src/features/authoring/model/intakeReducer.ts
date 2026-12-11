import { isJsonValue, isPlainObject } from '../../../contracts/jsonSafety';
import type { DraftSampleRow, JsonObject, JsonValue } from '../../../contracts/types';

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

export function applyIntakeCommand(state: IntakeState, command: IntakeCommand): IntakeState {
  switch (command.type) {
    case 'set_config':
      return { ...state, config: setAtPath(state.config, command.path, command.value) };
    case 'set_cell':
      return {
        ...state,
        rows: state.rows.map((row) => row.row_id === command.row_id
          ? { ...row, cells: { ...row.cells, [command.column]: command.value } }
          : row),
        pairing_confirmation: null,
      };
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

export function isAgentCommandSafe(value: unknown): value is Exclude<IntakeCommand, { type: 'clear_conditional' }> {
  if (!isPlainObject(value) || typeof value.type !== 'string') return false;
  if (value.type === 'clear_conditional' || 'confirmed' in value) return false;
  if (value.type === 'set_config') {
    return hasOnlyKeys(value, ['type', 'path', 'value']) &&
      Array.isArray(value.path) && value.path.length > 0 && value.path.length <= 16 &&
      value.path.every((segment) => typeof segment === 'string' &&
        !['snapshot_id', 'run_id', 'issues', 'revision', 'contract_sha256', '__proto__', 'prototype', 'constructor'].includes(segment)) &&
      isJsonValue(value.value);
  }
  if (value.type === 'set_cell') {
    return hasOnlyKeys(value, ['type', 'row_id', 'column', 'value']) &&
      typeof value.row_id === 'string' && typeof value.column === 'string' && typeof value.value === 'string';
  }
  if (value.type === 'add_rows') {
    return hasOnlyKeys(value, ['type', 'rows']) && Array.isArray(value.rows) && value.rows.every((row) => isPlainObject(row) &&
      hasOnlyKeys(row, ['row_id', 'cells']) && typeof row.row_id === 'string' && isPlainObject(row.cells) &&
      Object.values(row.cells).every((cell) => typeof cell === 'string'));
  }
  if (value.type === 'remove_rows') {
    return hasOnlyKeys(value, ['type', 'row_ids']) && Array.isArray(value.row_ids) && value.row_ids.every((id) => typeof id === 'string');
  }
  return value.type === 'apply_pairing' && hasOnlyKeys(value, ['type', 'pairing_proposal_id', 'proposal_digest']) &&
    typeof value.pairing_proposal_id === 'string' && typeof value.proposal_digest === 'string';
}
