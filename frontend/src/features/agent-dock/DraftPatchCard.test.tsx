import { render, screen, within } from '@testing-library/react';
import userEvent from '@testing-library/user-event';
import { expect, it, vi } from 'vitest';
import { ApiError } from '../../api/fetcher';
import type { DraftAgentContext } from '../../app/agent-context';
import { buildPatchReview, emptyIntakeState, type IntakePatchV1 } from '../authoring/model/intakePatch';
import { DraftPatchCard } from './DraftPatchCard';

it.each([
  { remove: 2, title: 'Replace all sample sheet rows with paired files', summary: ['Remove 2 current rows · Row 1 (A), Row 2'] },
  { remove: 1, title: 'Add paired files to the sample sheet', summary: ['Remove 1 current row · Row 1 (A)', 'Keep 1 current row · Row 2'] },
  { remove: 0, title: 'Add paired files to the sample sheet', summary: ['Keep 2 current rows · Row 1 (A), Row 2'] },
])('explains paired inputs when removing $remove original rows without exposing scan details', async ({ remove, title, summary }) => {
  const rows = [
    { row_id: 'scan-original-0', cells: { sample: 'A', fastq_1: 'file-original' } },
    { row_id: 'scan-original-1', cells: { sample: '/private/name', fastq_1: 'file-second' } },
  ];
  const input: IntakePatchV1 = {
    schema_version: 'intake-patch-v1', proposal_id: 'proposal', agent_id: 'agent', draft_id: 'draft',
    base_revision: 1, contract_sha256: 'abc',
    commands: [{ type: 'apply_pairing', pairing_proposal_id: 'pair-secret', proposal_digest: 'a'.repeat(64) }],
  };
  if (remove) input.commands.unshift({ type: 'remove_rows', row_ids: rows.slice(0, remove).map(row => row.row_id) });
  const grant: DraftAgentContext = {
    kind: 'draft', draft_id: 'draft', revision: 1, contract_sha256: 'abc', rows,
    previewPatch: () => ({ ok: true, value: input, diff: buildPatchReview(input.commands, { ...emptyIntakeState(), rows }, 'sample') }),
    applyPatch: vi.fn(),
  };
  render(<DraftPatchCard input={input} grant={grant} onLocate={vi.fn()} onReject={vi.fn()} onApplied={vi.fn()} />);
  expect(screen.getByRole('heading')).toHaveTextContent(title);
  const card = screen.getByRole('article');
  for (const line of summary) expect(card).toHaveTextContent(line);
  expect(card).toHaveTextContent(/Ask your agent for the file list/);
  expect(card).not.toHaveTextContent(/records after applying/);
  await userEvent.click(screen.getByText(/changes? in order/));
  expect(await screen.findByRole('table')).toHaveTextContent('Rows from paired files');
  expect(card).not.toHaveTextContent(/apply_pairing|pair-secret|scan-original|file-original|file-second|private/);
  expect(grant.applyPatch).not.toHaveBeenCalled();
  await userEvent.click(screen.getByRole('button', { name: 'Apply all to draft' }));
  expect(grant.applyPatch).toHaveBeenCalledTimes(1);
  expect(grant.applyPatch).toHaveBeenCalledWith(input);
});

it('shows final values first and keeps a failed whole-proposal write disabled', async () => {
  const user = userEvent.setup();
  const input: IntakePatchV1 = {
    schema_version: 'intake-patch-v1', proposal_id: 'proposal', agent_id: 'agent', draft_id: 'draft',
    base_revision: 2, contract_sha256: 'abc',
    commands: [
      { type: 'add_rows', rows: [{ row_id: 'new', cells: { code: 'temporary' } }] },
      { type: 'set_cell', row_id: 'new', column: 'code', value: 'final' },
      { type: 'set_cell', row_id: 'original', column: 'code', value: 'updated' },
    ],
  };
  const grant: DraftAgentContext = {
    kind: 'draft', draft_id: 'draft', revision: 2, contract_sha256: 'abc',
    rows: [{ row_id: 'original', cells: { code: 'initial' } }],
    previewPatch: () => ({
      ok: true, value: input, diff: buildPatchReview(input.commands, { ...emptyIntakeState(), rows: grant.rows }),
    }),
    focusCell: vi.fn(),
    applyPatch: vi.fn().mockRejectedValue(new Error('conflict')),
  };
  const onReject = vi.fn();
  const onApplied = vi.fn();
  render(<DraftPatchCard input={input} grant={grant} onLocate={vi.fn()} onReject={onReject} onApplied={onApplied} />);
  expect(screen.queryByRole('button', { name: 'Back to edit' })).toBeNull();
  const records = screen.getByRole('list', { name: 'Final records' });
  expect(records).toHaveTextContent('final');
  expect(records).not.toHaveTextContent('temporary');
  await user.click(within(records).getByRole('button'));
  expect(grant.focusCell).toHaveBeenCalledWith('original', 'code');
  expect(screen.queryByRole('table')).toBeNull();
  await user.click(screen.getByText('3 changes in order'));
  expect(await screen.findByRole('table')).toHaveTextContent('temporary');
  expect(grant.applyPatch).not.toHaveBeenCalled();
  await user.click(screen.getByRole('button', { name: 'Apply all to draft' }));
  expect(await screen.findByRole('alert')).toHaveTextContent('request a new proposal');
  expect(screen.getByRole('button', { name: 'Apply all to draft' })).toBeDisabled();
  expect(grant.applyPatch).toHaveBeenCalledTimes(1);
  expect(grant.applyPatch).toHaveBeenCalledWith(input);
  expect(onApplied).not.toHaveBeenCalled();
  await user.click(screen.getByRole('button', { name: 'Reject all' }));
  expect(onReject).toHaveBeenCalledTimes(1);
});

it('keeps a draft conflict distinct from a read-only context when the workbench freezes', async () => {
  const input: IntakePatchV1 = {
    schema_version: 'intake-patch-v1', proposal_id: 'proposal', agent_id: 'agent', draft_id: 'draft',
    base_revision: 1, contract_sha256: 'abc', commands: [{ type: 'set_config', path: ['count'], value: 0 }],
  };
  const grant: DraftAgentContext = {
    kind: 'draft', draft_id: 'draft', revision: 1, contract_sha256: 'abc', rows: [],
    previewPatch: () => ({ ok: true, value: input, diff: buildPatchReview(input.commands, emptyIntakeState()) }),
    applyPatch: vi.fn().mockRejectedValue(new ApiError(409, 'REVISION_CONFLICT', 'Conflict')),
  };
  const props = { input, onEdit: vi.fn(), onReject: vi.fn(), onLocate: vi.fn(), onApplied: vi.fn() };
  const { rerender } = render(<DraftPatchCard {...props} grant={null} />);
  expect(screen.getByRole('alert')).toHaveTextContent('PATCH_CONTEXT_FORBIDDEN');
  expect(screen.queryByRole('button', { name: 'Back to edit' })).toBeNull();
  rerender(<DraftPatchCard {...props} grant={grant} />);
  expect(screen.getByRole('button', { name: 'Back to edit' })).toBeEnabled();
  await userEvent.click(screen.getByRole('button', { name: 'Apply all to draft' }));
  rerender(<DraftPatchCard {...props} grant={{ ...grant, frozen: true }} />);
  expect(screen.getByRole('alert')).toHaveTextContent(/draft conflict.*Load server draft/i);
  expect(screen.queryByRole('button', { name: 'Back to edit' })).toBeNull();
  expect(screen.getByRole('button', { name: 'Apply all to draft' })).toBeDisabled();
  await userEvent.click(screen.getByRole('button', { name: 'Close review' }));
  expect(props.onReject).toHaveBeenCalledTimes(1);
  expect(grant.applyPatch).toHaveBeenCalledTimes(1);
  expect(props.onApplied).not.toHaveBeenCalled();
});
