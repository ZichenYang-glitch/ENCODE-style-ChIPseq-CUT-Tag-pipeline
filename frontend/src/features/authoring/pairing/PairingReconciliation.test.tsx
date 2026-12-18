import { act, fireEvent, screen } from '@testing-library/react';
import userEvent from '@testing-library/user-event';
import { beforeEach, expect, it, vi } from 'vitest';
import { createIntakeScan, listIntakeScanRoots } from '../../../api/generated/intake/intake';
import type { IntakeScanResponse } from '../../../api/generated/models';
import { renderWithProviders } from '../../../test/test-utils';
import { PairingReconciliation } from './PairingReconciliation';

vi.mock('../../../api/generated/intake/intake');
const scan = vi.mocked(createIntakeScan);
const draft = { draft_id: 'draft', base_revision: 2, contract_sha256: 'a'.repeat(64) };
const batch = 'project-a/batch-01';
const other = 'project-a/batch-02';
const apply = 'Apply Confirmed Pairs';

function response(id: string, ...folders: string[]): IntakeScanResponse {
  return {
    scan_id: id, next_cursor: null,
    files: folders.map(folder => ({
      file_ref: id + folder, display_path: folder + '/record.txt', size_bytes: 2, mtime: '2026-12-18T00:00:00Z',
    })),
    pairing_proposal: {
      ...draft, schema_version: 'pairing-proposal-v1', scan_id: id, proposal_id: id,
      proposal_digest: 'b'.repeat(64), created_at: '2026-12-18T00:00:00Z', expires_at: '2026-12-18T00:05:00Z',
      issues: [], entries: folders.map(folder => ({ operation: 'add', row_id: null, cells: { folder } })),
    },
  };
}

beforeEach(() => {
  vi.resetAllMocks();
  vi.mocked(listIntakeScanRoots).mockResolvedValue({ roots: [
    { root_id: 'in', display_name: 'Inputs' }, { root_id: 'alt', display_name: 'Archive' },
  ] });
});

async function mount() {
  const user = userEvent.setup();
  const onApply = vi.fn().mockResolvedValue(undefined);
  const onProposal = vi.fn();
  renderWithProviders(<PairingReconciliation workflowId="workflow" draftId={draft.draft_id}
    revision={draft.base_revision} contractSha256={draft.contract_sha256} onProposal={onProposal} onApply={onApply} />);
  const root = screen.getByLabelText('Controlled intake root');
  const input = screen.getByLabelText('Subfolder (optional)');
  await user.selectOptions(root, await screen.findByRole('option', { name: 'Inputs' }));
  return { user, root, input, submit: screen.getByText('Scan & Propose Pairs'), onApply, onProposal };
}

it('omits an empty prefix and retires the whole-root proposal before scanning a batch by keyboard', async () => {
  const current = response('scoped', batch);
  scan.mockResolvedValueOnce(response('all', batch, other)).mockResolvedValueOnce(current);
  const { user, input, submit, onApply, onProposal } = await mount();
  expect(screen.getByText(/Entire root/)).toBeVisible();
  await user.click(submit);
  await screen.findByText(other + '/record.txt');
  expect(scan.mock.calls[0][0]).toStrictEqual({ root_id: 'in', ...draft });
  expect(onProposal).toHaveBeenLastCalledWith(2);
  await user.type(input, batch);
  expect(screen.queryByText(apply)).toBeNull();
  expect(onProposal).toHaveBeenLastCalledWith(null);
  expect(screen.getByText(batch)).toBeVisible();
  await user.keyboard('{Enter}');
  await screen.findByText(batch + '/record.txt');
  expect(scan).toHaveBeenLastCalledWith({ root_id: 'in', prefix: batch, ...draft });
  expect(screen.queryByText(other + '/record.txt')).toBeNull();
  expect(onApply).not.toHaveBeenCalled();
  await user.click(screen.getByText(apply));
  expect(onApply).toHaveBeenCalledWith(current.pairing_proposal);
});

it('keeps the rejected path editable and never retries an invalid subfolder as the entire root', async () => {
  scan.mockRejectedValueOnce(new Error('missing')).mockResolvedValueOnce(response('fixed', batch));
  const { user, input, submit } = await mount();
  for (const value of ['   ', '/project', '../project', 'project//batch']) {
    fireEvent.change(input, { target: { value } });
    expect(input).toHaveAttribute('aria-invalid', 'true');
    expect(submit).toBeDisabled();
  }
  expect(scan).not.toHaveBeenCalled();
  await user.clear(input);
  await user.type(input, 'missing{Enter}');
  expect(await screen.findByRole('alert')).toHaveTextContent('Scan failed');
  expect(input).toHaveValue('missing');
  expect(scan).toHaveBeenCalledWith({ root_id: 'in', prefix: 'missing', ...draft });
  await user.clear(input);
  expect(screen.queryByRole('alert')).toBeNull();
  await user.type(input, batch + '{Enter}');
  await screen.findByText(apply);
  expect(scan).toHaveBeenCalledTimes(2);
});

it('ignores a late response after editing the scope and drops a visible proposal when switching roots', async () => {
  let resolve!: (value: IntakeScanResponse) => void;
  scan.mockReturnValueOnce(new Promise(done => { resolve = done; })).mockResolvedValueOnce(response('new', batch));
  const { user, root, input, submit, onProposal } = await mount();
  await user.click(submit);
  await screen.findByText('Scanning…');
  await user.type(input, batch + '{Enter}');
  await screen.findByText('new');
  onProposal.mockClear();
  await act(async () => resolve(response('old', other)));
  expect(onProposal).not.toHaveBeenCalled();
  expect(screen.getByText('new')).toBeVisible();
  await user.selectOptions(root, 'alt');
  expect(input).toHaveValue(batch);
  expect(screen.queryByText(apply)).toBeNull();
  expect(onProposal).toHaveBeenLastCalledWith(null);
});

it('discards an in-flight scan even if the user switches back to the same root without rescanning', async () => {
  let resolve!: (value: IntakeScanResponse) => void;
  scan.mockReturnValueOnce(new Promise(done => { resolve = done; }));
  const { user, root, submit, onProposal } = await mount();
  await user.click(submit);
  await screen.findByText('Scanning…');
  await user.selectOptions(root, 'alt');
  await user.selectOptions(root, 'in');
  await act(async () => resolve(response('old', other)));
  expect(onProposal).not.toHaveBeenCalledWith(2);
  expect(screen.queryByText(apply)).toBeNull();
  expect(submit).toBeEnabled();
});
