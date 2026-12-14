import { render, screen, within } from '@testing-library/react';
import userEvent from '@testing-library/user-event';
import { expect, it, vi } from 'vitest';
import type { DraftAgentContext } from '../../app/agent-context';
import { buildPatchReview, emptyIntakeState, type IntakePatchV1 } from '../authoring/model/intakePatch';
import { DraftPatchCard } from './DraftPatchCard';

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
