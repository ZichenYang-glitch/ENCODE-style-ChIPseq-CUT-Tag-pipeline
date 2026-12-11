import { describe, expect, it } from 'vitest';
import { buildPatchDiff, validateIntakePatch, type PatchContext } from './intakePatch';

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
    expect(buildPatchDiff(result.value.commands, { config: {}, options: {}, rows: context.rows, pairing_confirmation: null })).toEqual([
      { id: '0', target: 'row-1.sample', before: '001', after: '002' },
    ]);
  });

  it.each([
    [{ type: 'clear_conditional', controller_path: ['advanced'], confirmed: true }],
    [{ type: 'set_config', path: ['run_id'], value: 'forged' }],
    [{ type: 'set_config', path: ['hidden'], value: true }],
    [{ type: 'set_cell', row_id: 'row-1', column: 'sample', value: 1 }],
    [{ type: 'set_cell', row_id: 'missing', column: 'sample', value: 'S1' }],
  ])('fails closed for a malicious or hidden command', (commands) => {
    expect(validateIntakePatch(patch([commands]), context).ok).toBe(false);
  });

  it('rejects stale identity and read-only evidence contexts without writes', () => {
    expect(validateIntakePatch(patch([]), { ...context, revision: 5 }).ok).toBe(false);
    expect(validateIntakePatch(patch([{ type: 'remove_rows', row_ids: ['row-1'] }]), { ...context, allow_patch: false }))
      .toMatchObject({ ok: false, code: 'PATCH_CONTEXT_FORBIDDEN' });
  });
});
