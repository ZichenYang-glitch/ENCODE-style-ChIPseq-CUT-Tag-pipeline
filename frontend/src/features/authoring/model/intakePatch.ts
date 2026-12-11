import { isPlainObject } from '../../../contracts/jsonSafety';
import type { DraftSampleRow, JsonObject } from '../../../contracts/types';
import { isAgentCommandSafe, type IntakeCommand, type IntakeState } from './intakeReducer';

export type AgentIntakeCommand = Exclude<IntakeCommand, { type: 'clear_conditional' }>;

export interface IntakePatchV1 {
  schema_version: 'intake-patch-v1';
  proposal_id: string;
  agent_id: string;
  draft_id: string;
  base_revision: number;
  contract_sha256: string;
  commands: AgentIntakeCommand[];
}

export interface PatchContext {
  draft_id: string;
  revision: number;
  contract_sha256: string;
  rows: DraftSampleRow[];
  columns: string[];
  visible_config_paths?: Set<string>;
  allow_patch: boolean;
}

export type PatchValidation = { ok: true; value: IntakePatchV1 } | { ok: false; code: string; message: string };

function reject(code: string, message: string): PatchValidation {
  return { ok: false, code, message };
}

export function validateIntakePatch(input: unknown, context: PatchContext): PatchValidation {
  if (!context.allow_patch) return reject('PATCH_CONTEXT_FORBIDDEN', 'This surface is read-only.');
  if (!isPlainObject(input) || !Object.keys(input).every((key) =>
      ['schema_version', 'proposal_id', 'agent_id', 'draft_id', 'base_revision', 'contract_sha256', 'commands'].includes(key)) ||
      input.schema_version !== 'intake-patch-v1' ||
      typeof input.proposal_id !== 'string' || typeof input.agent_id !== 'string' ||
      input.draft_id !== context.draft_id || input.base_revision !== context.revision ||
      input.contract_sha256 !== context.contract_sha256 || !Array.isArray(input.commands)) {
    return reject('STALE_OR_INVALID_PATCH', 'The patch identity, revision, or contract is not current.');
  }
  if (input.commands.length === 0 || input.commands.length > 100 ||
      new TextEncoder().encode(JSON.stringify(input)).byteLength > 262_144) {
    return reject('PATCH_LIMIT_EXCEEDED', 'The patch exceeds the bounded proposal budget.');
  }
  const rowIds = new Set(context.rows.map((row) => row.row_id));
  const columns = new Set(context.columns);
  for (const command of input.commands) {
    if (!isAgentCommandSafe(command)) return reject('AGENT_COMMAND_FORBIDDEN', 'The patch contains a forbidden command or value.');
    if (command.type === 'set_config' && context.visible_config_paths &&
        !context.visible_config_paths.has(command.path.join('.'))) {
      return reject('HUMAN_CONDITIONAL_CLEAR_REQUIRED', 'Agent patches cannot write hidden fields.');
    }
    if (command.type === 'set_cell' && (!rowIds.has(command.row_id) || !columns.has(command.column))) {
      return reject('UNKNOWN_SAMPLE_TARGET', 'The patch targets an unknown stable row or column.');
    }
    if (command.type === 'remove_rows' && command.row_ids.some((id) => !rowIds.has(id))) {
      return reject('UNKNOWN_SAMPLE_TARGET', 'The patch targets an unknown stable row.');
    }
    if (command.type === 'add_rows') {
      if (context.rows.length + command.rows.length > 2_000) return reject('PATCH_LIMIT_EXCEEDED', 'The sample row ceiling would be exceeded.');
      for (const row of command.rows) {
        if (rowIds.has(row.row_id) || Object.keys(row.cells).some((column) => !columns.has(column))) {
          return reject('UNKNOWN_SAMPLE_TARGET', 'The patch introduces an unknown or duplicate sample identity.');
        }
        rowIds.add(row.row_id);
      }
    }
  }
  return { ok: true, value: input as unknown as IntakePatchV1 };
}

export interface PatchDiffRow {
  id: string;
  target: string;
  before: string;
  after: string;
}

export function buildPatchDiff(commands: AgentIntakeCommand[], state: IntakeState): PatchDiffRow[] {
  const rows = new Map(state.rows.map((row) => [row.row_id, row]));
  return commands.map((command, index) => {
    if (command.type === 'set_config') {
      let before: unknown = state.config;
      for (const segment of command.path) {
        before = isPlainObject(before) ? before[segment] : undefined;
      }
      return {
        id: `${index}`,
        target: `config.${command.path.join('.')}`,
        before: before === undefined ? '—' : JSON.stringify(before),
        after: JSON.stringify(command.value),
      };
    }
    if (command.type === 'set_cell') {
      return {
        id: `${index}`,
        target: `${command.row_id}.${command.column}`,
        before: rows.get(command.row_id)?.cells[command.column] ?? '',
        after: command.value,
      };
    }
    return {
      id: `${index}`,
      target: command.type,
      before: '—',
      after: command.type === 'add_rows' ? `${command.rows.length} rows` :
        command.type === 'remove_rows' ? command.row_ids.join(', ') : command.pairing_proposal_id,
    };
  });
}

export function emptyIntakeState(config: JsonObject = {}, options: JsonObject = {}): IntakeState {
  return { config, options, rows: [], pairing_confirmation: null };
}
