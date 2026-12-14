import { QueryClientProvider } from '@tanstack/react-query';
import { fireEvent, render, screen } from '@testing-library/react';
import userEvent from '@testing-library/user-event';
import { createMemoryRouter, RouterProvider } from 'react-router-dom';
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { ApiError } from '../../api/fetcher';
import { AgentProvider, useAgentContext } from '../../app/agent-context';
import { ThemeProvider } from '../../app/theme';
import { createAuthoringSchemaFixture } from '../../contracts/test-fixtures';
import { createTestQueryClient } from '../../test/test-utils';
import { NewRunPage } from './new-run';

const api = vi.hoisted(() => ({
  getWorkflowSchema: vi.fn(), getIntakeDraft: vi.fn(), putIntakeDraft: vi.fn(),
  validateWorkflow: vi.fn(), createRun: vi.fn(),
}));
vi.mock('../../api/generated/workflows/workflows', () => api);

const schema = { ...createAuthoringSchemaFixture(), contract_sha256: 'a'.repeat(64) };
const pending = {
  draft_id: 'draft-1', revision: 3, workflow_id: 'example', pack_id: 'example',
  requires_pack_confirmation: true, pack_version: '2.1', pack_lock_sha256: 'b'.repeat(64),
  contract_sha256: schema.contract_sha256, config: { threads: 16 }, options: { strict_inputs: false },
  sample_rows: [{ row_id: 'row-1', cells: { sample: '001', fastq_1: 'left', fastq_2: 'right', layout: 'PE' } }],
  intake: {}, pairing_confirmation: null,
};
const confirmed = { ...pending, revision: 4, requires_pack_confirmation: false };

function GrantProbe() {
  const { grant } = useAgentContext();
  return grant?.kind === 'draft' ? <p>Agent access at revision {grant.revision}</p> : null;
}

function mount() {
  const router = createMemoryRouter([
    { path: '/workflows/:workflowId/new-run', element: <NewRunPage /> },
    { path: '/workflows', element: <p>All packs</p> },
  ], { initialEntries: ['/workflows/example/new-run'] });
  render(
    <QueryClientProvider client={createTestQueryClient()}>
      <ThemeProvider><AgentProvider><RouterProvider router={router} /><GrantProbe /></AgentProvider></ThemeProvider>
    </QueryClientProvider>,
  );
  return userEvent.setup();
}

beforeEach(() => {
  vi.resetAllMocks();
  api.getWorkflowSchema.mockResolvedValue(schema);
  api.getIntakeDraft.mockResolvedValue(pending);
});

afterEach(() => { vi.restoreAllMocks(); });

describe('pack changes on saved drafts', () => {
  it('asks before changing only the fixed reference and keeps the existing row and settings', async () => {
    api.getWorkflowSchema.mockResolvedValue({ ...schema, bound_reference_profile_revision_id: 'current-ref' });
    api.getIntakeDraft.mockResolvedValue({ ...pending, requires_pack_confirmation: false, reference_profile_revision_id: 'saved-ref' });
    api.putIntakeDraft.mockResolvedValue({ ...confirmed, reference_profile_revision_id: 'current-ref' });
    const user = mount();
    expect(await screen.findByText('saved-ref')).toBeVisible();
    expect(screen.getByText('current-ref')).toBeVisible();
    expect(screen.queryByText(/Agent access/)).toBeNull();
    expect(api.putIntakeDraft).not.toHaveBeenCalled();
    await user.click(screen.getByRole('button', { name: 'Use current reference' }));
    expect(await screen.findByText('Draft saved · revision 4')).toBeVisible();
    expect(screen.getByText('Agent access at revision 4')).toBeVisible();
    expect(api.putIntakeDraft.mock.calls).toEqual([['example', {
      draft_id: pending.draft_id, base_revision: 3, contract_sha256: schema.contract_sha256,
      confirm_pack_lock_sha256: pending.pack_lock_sha256, reference_profile_revision_id: 'current-ref',
    }]]);
  });

  it('allows inspecting saved values and leaving with no writes or agent access', async () => {
    const user = mount();
    expect(await screen.findByText('example 2.1')).toBeVisible();
    expect(screen.queryByText(pending.draft_id)).toBeNull();
    expect(screen.getByText('Revision 3 · 1 row')).toBeVisible();
    await user.click(screen.getByText('View saved inputs'));
    const values = await screen.findByText(/"threads": 16/);
    expect(screen.getByText(pending.draft_id)).toBeVisible();
    expect(screen.getByText(pending.pack_lock_sha256)).toBeVisible();
    expect(values).toHaveTextContent('"strict_inputs": false');
    expect(values).toHaveTextContent('"fastq_2": "right"');
    expect(screen.queryByText(/Agent access/)).toBeNull();
    expect(screen.queryByTestId('author-workbench')).toBeNull();
    await user.click(screen.getByRole('link', { name: 'Leave draft unchanged' }));
    expect(await screen.findByText('All packs')).toBeVisible();
    expect(api.putIntakeDraft).not.toHaveBeenCalled();
  });

  it('sends only a lock confirmation and opens the saved revision for review', async () => {
    api.putIntakeDraft.mockResolvedValue(confirmed);
    const user = mount();
    await user.click(await screen.findByRole('button', { name: 'Use current pack' }));
    expect(await screen.findByText('Draft saved · revision 4')).toBeVisible();
    expect(screen.getByText('Agent access at revision 4')).toBeVisible();
    expect(api.putIntakeDraft.mock.calls).toEqual([['example', {
      draft_id: pending.draft_id, base_revision: 3, contract_sha256: schema.contract_sha256,
      confirm_pack_lock_sha256: pending.pack_lock_sha256,
    }]]);
    expect(api.validateWorkflow).not.toHaveBeenCalled();
    expect(api.createRun).not.toHaveBeenCalled();
  });

  it.each([409, 500])('keeps the draft on HTTP %i and reloads only on request', async (status) => {
    api.putIntakeDraft.mockRejectedValue(new ApiError(status, 'FAILED', 'Could not confirm this pack.'));
    const user = mount();
    await user.click(await screen.findByRole('button', { name: 'Use current pack' }));
    expect(await screen.findByRole('alert')).toHaveTextContent('Reload');
    expect(screen.getByText('Revision 3 · 1 row')).toBeVisible();
    expect(screen.queryByText(/Agent access/)).toBeNull();
    expect(api.getIntakeDraft).toHaveBeenCalledTimes(1);
    api.getIntakeDraft.mockResolvedValue({ ...pending, pack_version: '2.2', pack_lock_sha256: 'c'.repeat(64) });
    await user.click(screen.getByRole('button', { name: 'Reload draft' }));
    expect(await screen.findByText('example 2.2')).toBeVisible();
    await user.click(screen.getByText('View saved inputs'));
    expect(await screen.findByText('c'.repeat(64))).toBeVisible();
    expect(api.putIntakeDraft).toHaveBeenCalledTimes(1);
  });

  it.each([{ revision: 5 }, { draft_id: 'another' }, { requires_pack_confirmation: true }, { pack_lock_sha256: 'e'.repeat(64) }, { pack_lock_sha256: undefined }])(
    'keeps the workbench locked when confirmation returns %o', async (change) => {
      api.putIntakeDraft.mockResolvedValue({ ...confirmed, ...change });
      const user = mount();
      await user.click(await screen.findByRole('button', { name: 'Use current pack' }));
      expect(await screen.findByRole('alert')).toHaveTextContent('Reload');
      expect(screen.queryByText(/Agent access/)).toBeNull();
      expect(screen.queryByTestId('author-workbench')).toBeNull();
    },
  );

  it('retains local edits on incompatible reload and revokes agent access on a new lock', async () => {
    vi.spyOn(HTMLElement.prototype, 'offsetHeight', 'get').mockReturnValue(416);
    vi.spyOn(HTMLElement.prototype, 'offsetWidth', 'get').mockReturnValue(1280);
    api.getIntakeDraft.mockResolvedValueOnce({ ...pending, requires_pack_confirmation: false });
    api.putIntakeDraft.mockRejectedValue(new ApiError(409, 'CONFLICT', 'Pack changed.'));
    const user = mount();
    expect(await screen.findByText('Agent access at revision 3')).toBeVisible();
    const input = await screen.findByDisplayValue('right');
    fireEvent.change(input, { target: { value: 'edited' } });
    const reload = await screen.findByRole('button', { name: 'Load server draft' }, { timeout: 2000 });
    api.getWorkflowSchema.mockResolvedValueOnce({ ...schema, contract_sha256: 'd'.repeat(64) });
    await user.click(reload);
    expect(await screen.findByText(/Switch back to the original pack/)).toBeVisible();
    expect(input).toHaveValue('edited');
    expect(screen.getByRole('button', { name: 'Export local copy' })).toBeEnabled();
    await user.click(reload);
    expect(await screen.findByRole('button', { name: 'Use current pack' })).toBeEnabled();
    expect(screen.queryByText(/Agent access/)).toBeNull();
    expect(api.putIntakeDraft).toHaveBeenCalledTimes(1);
  });

  it('explains how to restore an incompatible form without offering migration', async () => {
    api.getIntakeDraft.mockResolvedValue({ ...pending, contract_sha256: 'd'.repeat(64) });
    mount();
    expect(await screen.findByRole('alert')).toHaveTextContent('Switch back to the original pack');
    expect(screen.queryByText(/Agent access/)).toBeNull();
    expect(screen.queryByRole('button', { name: 'Use current pack' })).toBeNull();
    expect(api.putIntakeDraft).not.toHaveBeenCalled();
  });
});
