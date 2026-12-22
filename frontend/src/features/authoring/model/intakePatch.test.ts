import { describe, expect, it } from 'vitest';
import { readWorkbenchSchema } from '../../../contracts/schemaContract';
import { createAuthoringSchemaFixture } from '../../../contracts/test-fixtures';
import { reviewAgentPatch } from './draftFeedback';
import { buildPatchReview, validateIntakePatch, type PatchContext } from './intakePatch';
import { applyIntakeCommand } from './intakeReducer';

const context: PatchContext = {
  draft_id: 'draft-1', revision: 4, contract_sha256: 'abc', columns: ['sample', 'fastq_2'],
  rows: [{ row_id: 'row-1', cells: { sample: '001', fastq_2: '' } }],
  visible_config_paths: new Set(['threads']), allow_patch: true,
};
const patch = (commands: unknown[]) => ({
  schema_version: 'intake-patch-v1', proposal_id: 'proposal', agent_id: 'agent', draft_id: 'draft-1',
  base_revision: 4, contract_sha256: 'abc', commands,
});

describe('IntakePatchV1 isolation', () => {
  it('accepts a bounded visible patch and renders stable before/after values', () => {
    const result = validateIntakePatch(patch([{ type: 'set_cell', row_id: 'row-1', column: 'sample', value: '002' }]), context);
    expect(result.ok).toBe(true);
    if (!result.ok) return;
    expect(buildPatchReview(result.value.commands, { config: {}, options: {}, rows: context.rows, pairing_confirmation: null }).changes).toEqual([
      { id: '0', target: 'row-1.sample', before: '001', after: '002', cell: { row_id: 'row-1', column: 'sample' } },
    ]);
  });

  it('reviews changes in execution order without editing the live draft', () => {
    const state = { config: { threads: 2 }, options: {}, rows: context.rows, pairing_confirmation: null };
    const review = buildPatchReview([
      { type: 'set_config', path: ['threads'], value: 3 },
      { type: 'set_config', path: ['threads'], value: 4 },
      { type: 'set_cell', row_id: 'row-1', column: 'sample', value: '002' },
      { type: 'remove_rows', row_ids: ['row-1'] },
      { type: 'add_rows', rows: [{ row_id: 'new', cells: { sample: '003' } }] },
      { type: 'set_cell', row_id: 'new', column: 'sample', value: '004' },
    ], state);
    const diff = review.changes;
    expect(review).toMatchObject({
      added: 1, removed: 1, edits: 4, total: 1,
      records: [
        { id: 'row-1', status: 'Removed', fields: [] },
        { id: 'new', status: 'Added', fields: [{ target: 'sample', after: '004', cell: undefined }] },
      ],
      other: [{ target: 'config.threads', before: '2', after: '4' }],
    });
    expect(diff[1]).toMatchObject({ before: '3', after: '4' });
    expect(diff[3].before).toContain('"002"');
    expect(diff[3].after).toBeUndefined();
    expect(diff[4].after).toContain('"003"');
    expect(diff[5]).toMatchObject({ before: '003', after: '004' });
    expect(diff[5].cell).toBeUndefined();
    expect(state.config.threads).toBe(2);
    expect(state.rows[0].cells.sample).toBe('001');
  });

  it('groups repeated edits by original record and column without inventing navigation for temporary IDs', () => {
    const review = buildPatchReview([
      { type: 'set_cell', row_id: 'row-1', column: 'sample', value: 'intermediate' },
      { type: 'add_rows', rows: [{ row_id: 'temp', cells: {} }] },
      { type: 'set_cell', row_id: 'temp', column: 'sample', value: 'new' },
      { type: 'set_cell', row_id: 'row-1', column: 'fastq_2', value: 'other' },
      { type: 'set_cell', row_id: 'row-1', column: 'sample', value: 'final' },
      { type: 'remove_rows', row_ids: ['temp'] },
      { type: 'apply_pairing', pairing_proposal_id: 'proposal', proposal_digest: 'a'.repeat(64) },
    ], { config: {}, options: {}, rows: context.rows, pairing_confirmation: null });
    expect(review.total).toBeNull();
    expect(review.records).toMatchObject([
      { id: 'row-1', status: 'Edited', fields: [
        { target: 'sample', before: '001', after: 'final', cell: { row_id: 'row-1', column: 'sample' } },
        { target: 'fastq_2', before: '', after: 'other', cell: { row_id: 'row-1', column: 'fastq_2' } },
      ] },
      { id: 'temp', status: 'Not retained', fields: [] },
    ]);
    expect(review.changes[2].cell).toBeUndefined();
    expect(review.changes[4].before).toBe('intermediate');
    expect(review.other).toEqual([]);
    expect(review.pairing).toEqual({ kept: ['Row 1'], removed: [] });
    expect(review.changes.at(-1)).toMatchObject({ target: 'Add to sample sheet', after: 'Rows from paired files' });
  });

  it('tracks live IDs and the record limit across commands', () => {
    const remove = { type: 'remove_rows', row_ids: ['row-1'] };
    const add = (id: string) => ({ type: 'add_rows', rows: [{ row_id: id, cells: { sample: '002' } }] });
    for (const commands of [
      [remove, remove], [remove, add('row-1')], [add('invalid id')],
      [{ type: 'remove_rows', row_ids: ['row-1', 'row-1'] }], [{ type: 'remove_rows', row_ids: [] }],
      [{ type: 'add_rows', rows: [] }], [remove, { type: 'set_cell', row_id: 'row-1', column: 'sample', value: 'now gone' }],
    ]) expect(validateIntakePatch(patch(commands), context)).toMatchObject({ ok: false, code: 'UNKNOWN_SAMPLE_TARGET' });
    const full = { ...context, rows: Array.from({ length: 2000 }, (_, i) => ({ row_id: 'row-' + i, cells: {} })) };
    expect(validateIntakePatch(patch([remove, add('new')]), full).ok).toBe(true);
    expect(validateIntakePatch(patch([remove, add('new'), add('another')]), full))
      .toMatchObject({ ok: false, code: 'PATCH_LIMIT_EXCEEDED' });
  });

  it.each([
    [{ type: 'clear_conditional', controller_path: ['advanced'], confirmed: true }],
    [{ type: 'set_config', path: ['run_id'], value: 'forged' }],
    [{ type: 'set_config', path: ['hidden'], value: true }],
    [{ type: 'set_cell', row_id: 'row-1', column: 'sample', value: 1 }],
    [{ type: 'set_cell', row_id: 'missing', column: 'sample', value: 'S1' }],
    [{ type: 'add_rows', rows: [{ row_id: 'r2', cells: { sample: 'S2' }, annotations: { display_name: 'B' } }] }],
  ])('fails closed for a malicious or hidden command', (commands) => {
    expect(validateIntakePatch(patch([commands]), context).ok).toBe(false);
  });

  it('rejects stale identity and read-only evidence contexts without writes', () => {
    expect(validateIntakePatch(patch([]), { ...context, revision: 5 }).ok).toBe(false);
    expect(validateIntakePatch(patch([{ type: 'remove_rows', row_ids: ['row-1'] }]), { ...context, allow_patch: false }))
      .toMatchObject({ ok: false, code: 'PATCH_CONTEXT_FORBIDDEN' });
  });

  it('checks each identifier and UTF-8 byte bound even when another command replaces the value', () => {
    const edit = (value: string) => ({ type: 'set_cell', row_id: 'row-1', column: 'sample', value });
    const limit = '界'.repeat(1365) + 'a';
    const valid = patch([edit(limit), edit('Final')]);
    expect(validateIntakePatch(valid, context).ok).toBe(true);
    expect(validateIntakePatch(valid, { ...context, max_sample_cell_length: 12 }).ok).toBe(false);
    for (const bad of ['', 'invalid id', '-prefix', 'a'.repeat(129)]) {
      for (const key of ['proposal_id', 'agent_id']) {
        expect(validateIntakePatch({ ...valid, [key]: bad }, context).ok).toBe(false);
      }
    }
    for (const bad of [limit + 'b', 'a'.repeat(4097), 'a/b', 'a\\b', 'a\nb', 'a\rb', 'a\0b']) {
      expect(validateIntakePatch(patch([edit(bad), edit('Final')]), context).ok).toBe(false);
      expect(validateIntakePatch(patch([{ type: 'set_config', path: ['threads'], value: bad }]), context).ok).toBe(false);
      const add = { type: 'add_rows', rows: [{ row_id: 'added', cells: { sample: bad } }] };
      expect(validateIntakePatch(patch([add, { type: 'remove_rows', row_ids: ['added'] }]), context).ok).toBe(false);
    }
  });

  it('keeps draft-only field names, invalid paths and non-scalar values out of agent commands', () => {
    const config = (path: string[], value: unknown) => ({ type: 'set_config', path, value });
    const unrestricted = { ...context, visible_config_paths: undefined, columns: ['file_ref'] };
    for (const command of [
      config(['threads'], {}), config(['threads'], null), config(['base_revision'], 1),
      config(Array(9).fill('nested'), 2), config(['confirmed'], true),
      { type: 'set_cell', row_id: 'row-1', column: 'file_ref', value: 'unverified' },
      { type: 'apply_pairing', pairing_proposal_id: 'proposal', proposal_digest: 'invalid' },
    ]) expect(validateIntakePatch(patch([command]), unrestricted).ok).toBe(false);
    expect(validateIntakePatch(patch([config(Array(8).fill('nested'), true)]), unrestricted).ok).toBe(true);
  });

  it('invalidates pairing on generic path_columns edits and allows apply_pairing replacement previews', () => {
    const confirmed = {
      config: {},
      options: {},
      rows: [{ row_id: 'scan-1-0', cells: { sample: 'a', input_file: 'file-1', group: 'ctrl' } }],
      pairing_confirmation: { scan_id: 's1', pairing_proposal_id: 'p1', confirmed_at: '2026-12-21T00:00:00Z', proposal_digest: 'a'.repeat(64) },
    };
    const metaEdit = applyIntakeCommand(confirmed, { type: 'set_cell', row_id: 'scan-1-0', column: 'group', value: 'treat' }, ['input_file']);
    expect(metaEdit.pairing_confirmation).toEqual(confirmed.pairing_confirmation);
    const fileEdit = applyIntakeCommand(confirmed, { type: 'set_cell', row_id: 'scan-1-0', column: 'input_file', value: '' }, ['input_file']);
    expect(fileEdit.pairing_confirmation).toBeNull();

    const fixture = createAuthoringSchemaFixture();
    fixture.sample_schema = {
      $schema: 'https://json-schema.org/draft/2020-12/schema',
      type: 'array',
      minItems: 1,
      'x-helixweave-path-columns': ['input_file'],
      items: {
        type: 'object',
        additionalProperties: false,
        required: ['sample', 'input_file'],
        properties: {
          sample: { type: 'string' },
          input_file: { type: 'string', minLength: 1, pattern: '\\.tsv$' },
          group: { type: 'string' },
        },
      },
    };
    const parsed = readWorkbenchSchema(fixture);
    expect(parsed.ok).toBe(true);
    if (!parsed.ok) return;
    const draft = {
      schema_version: 'intake-draft-workbench-v1' as const,
      draft_id: 'draft-1',
      workflow_id: 'wf',
      pack_id: 'wf',
      revision: 4,
      contract_sha256: 'abc',
      updated_at: '2026-12-21T00:00:00Z',
      config: {},
      options: {},
      yaml_text: '',
      reference_profile_revision_id: null,
      sample_rows: confirmed.rows,
      intake: { bindings: [{ id: 'file-1', kind: 'local', relative_path: 'a.tsv' }] },
      pairing_confirmation: confirmed.pairing_confirmation,
    };
    const replacement = reviewAgentPatch(patch([
      { type: 'remove_rows', row_ids: ['scan-1-0'] },
      { type: 'apply_pairing', pairing_proposal_id: 'p2', proposal_digest: 'b'.repeat(64) },
    ]), draft, confirmed, parsed.value);
    expect(replacement.ok).toBe(true);
  });
});
