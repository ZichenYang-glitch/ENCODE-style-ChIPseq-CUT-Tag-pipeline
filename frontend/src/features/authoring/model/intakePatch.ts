import { isPlainObject } from '../../../contracts/jsonSafety';
import { PLATFORM_AUTHORING_LIMITS } from '../../../contracts/schemaContract';
import type { DraftSampleRow, JsonObject } from '../../../contracts/types';
import { applyIntakeCommand, isAgentCommandSafe, isPatchIdentifier, type IntakeCommand, type IntakeState } from './intakeReducer';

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
  max_sample_cell_length?: number;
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
      !isPatchIdentifier(input.proposal_id) || !isPatchIdentifier(input.agent_id) ||
      input.draft_id !== context.draft_id || input.base_revision !== context.revision ||
      input.contract_sha256 !== context.contract_sha256 || !Array.isArray(input.commands)) {
    return reject('STALE_OR_INVALID_PATCH', 'The patch identity, revision, or contract is not current.');
  }
  if (input.commands.length === 0 || input.commands.length > 100 ||
      new TextEncoder().encode(JSON.stringify(input)).byteLength > 262_144) {
    return reject('PATCH_LIMIT_EXCEEDED', 'The patch exceeds the bounded proposal budget.');
  }
  const rowIds = new Set(context.rows.map((row) => row.row_id));
  const removed = new Set<string>();
  const columns = new Set(context.columns);
  for (const command of input.commands) {
    if (!isAgentCommandSafe(command, context.max_sample_cell_length)) {
      return reject('AGENT_COMMAND_FORBIDDEN', 'The patch contains a forbidden command or value.');
    }
    if (command.type === 'set_config' && context.visible_config_paths &&
        !context.visible_config_paths.has(command.path.join('.'))) {
      return reject('HUMAN_CONDITIONAL_CLEAR_REQUIRED', 'Agent patches cannot write hidden fields.');
    }
    if (command.type === 'set_cell' && (!rowIds.has(command.row_id) || !columns.has(command.column))) {
      return reject('UNKNOWN_SAMPLE_TARGET', 'The patch targets an unknown stable row or column.');
    }
    if (command.type === 'remove_rows') {
      if (!command.row_ids.length) return reject('UNKNOWN_SAMPLE_TARGET', 'No records were selected for removal.');
      for (const id of command.row_ids) {
        if (!rowIds.delete(id)) return reject('UNKNOWN_SAMPLE_TARGET', 'The patch targets a missing or already removed record.');
        removed.add(id);
      }
    }
    if (command.type === 'add_rows') {
      if (!command.rows.length) return reject('UNKNOWN_SAMPLE_TARGET', 'No records were supplied.');
      if (rowIds.size + command.rows.length > PLATFORM_AUTHORING_LIMITS.max_sample_rows) return reject('PATCH_LIMIT_EXCEEDED', 'The sample row ceiling would be exceeded.');
      for (const row of command.rows) {
        if (!isPatchIdentifier(row.row_id) || rowIds.has(row.row_id) || removed.has(row.row_id) ||
            Object.keys(row.cells).some((column) => !columns.has(column))) {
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
  before?: string;
  after?: string;
  cell?: { row_id: string; column: string; label?: string };
}

function describeCells(row: DraftSampleRow) {
  return Object.entries(row.cells).map(([name, value]) => `${name}  ${JSON.stringify(value)}`).join('\n');
}

function configValue(config: JsonObject, path: string[]) {
  let value: unknown = config;
  for (const segment of path) value = isPlainObject(value) ? value[segment] : undefined;
  return value === undefined ? undefined : JSON.stringify(value);
}

export function buildPatchReview(
  commands: AgentIntakeCommand[],
  state: IntakeState,
  identity: string | null = null,
  pathColumns?: readonly string[],
) {
  // A command can affect multiple rows. Later edits see the preceding edits,
  // while navigation can only target cells already in the live draft.
  const live = new Map(state.rows.map(row => [row.row_id, row]));
  // Use original sheet positions even when names repeat or an edit renames a row.
  const paired = commands.some(command => command.type === 'apply_pairing');
  const labels = new Map<string, string>();
  if (paired) state.rows.forEach(({ row_id, cells }, index) => {
    const name = identity && cells[identity];
    const short = name && /^[\p{L}\p{N}_. -]{1,32}$/u.test(name) && name.trim() === name;
    labels.set(row_id, `Row ${index + 1}${short ? ` (${name})` : ''}`);
  });
  const visibleBefore = (value?: string) => paired && value && /[/\\]/.test(value) ? 'Path hidden' : value;
  const touched = new Map<string, Set<string>>();
  const settings = new Map<string, string[]>();
  const other: PatchDiffRow[] = [];
  let added = 0, removed = 0;
  let preview = state;
  const changes = commands.flatMap<PatchDiffRow>((command, index) => {
    const prior = preview;
    preview = applyIntakeCommand(prior, command, pathColumns);
    if (command.type === 'set_config') {
      settings.set(JSON.stringify(command.path), command.path);
      return {
        id: `${index}`,
        target: `config.${command.path.join('.')}`,
        before: visibleBefore(configValue(prior.config, command.path)),
        after: JSON.stringify(command.value),
      };
    }
    if (command.type === 'set_cell') {
      const { row_id, column } = command;
      if (!touched.has(row_id)) touched.set(row_id, new Set());
      touched.get(row_id)!.add(column);
      return {
        id: `${index}`,
        target: `${labels.get(row_id) ?? row_id}.${column}`,
        before: visibleBefore(prior.rows.find(row => row.row_id === row_id)?.cells[column]),
        after: command.value,
        cell: live.has(row_id) ? { row_id, column } : undefined,
      };
    }
    if (command.type === 'add_rows') {
      added += command.rows.length;
      for (const row of command.rows) touched.set(row.row_id, new Set());
      return command.rows.map(row => ({
        id: `${index}:${row.row_id}`, target: `Add record · ${row.row_id}`, after: describeCells(row),
      }));
    }
    if (command.type === 'remove_rows') {
      removed += command.row_ids.length;
      for (const id of command.row_ids) touched.set(id, new Set());
      const rows = new Map(prior.rows.map(row => [row.row_id, row]));
      return command.row_ids.map(id => paired ? {
        id: `${index}:${id}`, target: 'Remove from sample sheet', before: labels.get(id) ?? id,
      } : {
        id: `${index}:${id}`, target: `Remove record · ${id}`, before: describeCells(rows.get(id)!),
      });
    }
    return { id: `${index}`, target: 'Add to sample sheet', after: 'Rows from paired files' };
  });

  // Read final values from the same reducer pass as the ordered diff. A new
  // record can be edited or removed before the proposal is complete.
  const final = new Map(preview.rows.map(row => [row.row_id, row]));
  const records = Array.from(touched, ([id, columns]) => {
    const before = live.get(id);
    const after = final.get(id);
    if (!after) return { id, status: before ? 'Removed' : 'Not retained', fields: [] };
    const fields = Array.from(before ? columns : Object.keys(after.cells), column => ({
      id: column, target: column,
      before: visibleBefore(before?.cells[column]), after: after.cells[column],
      cell: before ? { row_id: id, column, label: labels.get(id) } : undefined,
    }));
    const status = !before ? 'Added' : fields.every(field => before.cells[field.id] === field.after) ? 'Unchanged' : 'Edited';
    return { id, label: labels.get(id), status, fields };
  });
  for (const [id, path] of settings) {
    other.push({
      id, target: `config.${path.join('.')}`,
      before: visibleBefore(configValue(state.config, path)), after: configValue(preview.config, path),
    });
  }
  // Only the server can expand a pairing proposal into its confirmed records.
  const pairing = paired ? { removed: [] as string[], kept: [] as string[] } : null;
  if (pairing) {
    for (const [id, label] of labels) (final.has(id) ? pairing.kept : pairing.removed).push(label);
  }
  const total = paired ? null : preview.rows.length;
  return { next: preview, changes, records, other, added, removed, edits: changes.length - added - removed, total, pairing };
}

export function emptyIntakeState(config: JsonObject = {}, options: JsonObject = {}): IntakeState {
  return { config, options, rows: [], pairing_confirmation: null };
}
