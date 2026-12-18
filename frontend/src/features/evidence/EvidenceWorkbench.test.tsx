import { act, fireEvent, render, screen, waitFor, within } from '@testing-library/react';
import userEvent from '@testing-library/user-event';
import { MemoryRouter, Route, Routes, useLocation } from 'react-router-dom';
import { QueryClient, QueryClientProvider, useQueryClient } from '@tanstack/react-query';
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { ApiError } from '../../api/fetcher';
import type { RunRecord, TaskEvidenceItem, TaskEvidenceResponse } from '../../api/generated/models';
import { AgentProvider, useAgentContext } from '../../app/agent-context';
import { RunDetailPage } from '../../routes/runs/detail';
import { renderWithProviders } from '../../test/test-utils';
import { EvidenceWorkbench } from './EvidenceWorkbench';

const api = vi.hoisted(() => ({
  getRun: vi.fn(), getRunTaskEvidence: vi.fn(), startRun: vi.fn(), cancelRun: vi.fn(), triggerPreflight: vi.fn(), listRunLogs: vi.fn(),
}));
vi.mock('../../api/generated/runs/runs', () => api);

const run: RunRecord = {
  run_id: 'run-1', workflow_id: 'pack-1', revision: 3, state: 'failed', active_attempt_id: 'attempt-2',
  parent_attempt_id: 'attempt-1', resume_eligible: true, resume_reasons: [], cache_envelope_sha256: 'b'.repeat(64),
  isolation_level: 'cgroup_v2', cleanup_scope: 'process_tree', created_at: '2026-01-01T00:00:00Z', updated_at: '2026-01-01T00:00:00Z',
};
const failed: TaskEvidenceItem = {
  task_key: 'task-failed', attempt_id: 'attempt-2', process: 'FQC', execution: 'FAILED', sample_id: null,
  sample_attribution: 'UNASSIGNED', task_hash: 'hash', native_id: '17', exit_status: 137,
  started_at: null, completed_at: null, duration_seconds: null, log_artifact_id: 'log-1', filtered_upstream: false,
};

function emptyEvidence(run_id: string, { attempt_id }: { attempt_id: string }): TaskEvidenceResponse {
  return { run_id, attempt_id, items: [], next_cursor: null, complete: true, issues: [] };
}

describe('Same Run resume', () => {
  const retryable = {
    ...run, state: 'retryable' as const, active_attempt_id: null, last_attempt_id: 'A2', parent_attempt_id: 'A2',
  };
  const attempts = [{ attempt_id: 'A1' }, { attempt_id: 'A2' }];
  const button = (name: string) => screen.getByRole('button', { name });

  beforeEach(() => {
    vi.clearAllMocks();
    api.getRun.mockResolvedValue({ run: retryable, attempts });
    api.getRunTaskEvidence.mockImplementation(emptyEvidence);
    api.startRun.mockResolvedValue({ run: retryable });
  });

  function delayRunRead() {
    let finish!: (value: { run: RunRecord }) => void;
    api.getRun.mockReturnValueOnce(new Promise(resolve => { finish = resolve; }));
    return (next: RunRecord) => act(async () => { finish({ run: next }); });
  }

  it('keeps Tasks on A1 and sends only the reviewed A2 resume after a separate confirmation', async () => {
    const user = userEvent.setup();
    renderWithProviders(<EvidenceWorkbench initialRun={retryable} />);
    await user.selectOptions(screen.getByLabelText('Attempt'), await screen.findByRole('option', { name: 'A1' }));
    expect(api.getRunTaskEvidence).toHaveBeenLastCalledWith(run.run_id, expect.objectContaining({ attempt_id: 'A1' }));
    expect(screen.getByText('Resume available')).toBeVisible();
    await user.click(button('Resume same Run'));
    const dialog = within(screen.getByRole('dialog'));
    expect(dialog.getByText('A2')).toBeVisible();
    expect(dialog.getByText('Revision 3')).toBeVisible();
    expect(dialog.getByText('b'.repeat(64))).toBeVisible();
    fireEvent.click(dialog.getByRole('button', { name: 'Confirm controlled resume' }), { detail: 2 });
    await user.click(dialog.getByRole('button', { name: 'Cancel' }));
    expect(api.startRun).not.toHaveBeenCalled();
    await user.click(button('Resume same Run'));
    api.getRun.mockResolvedValue({ run: { ...retryable, state: 'queued', active_attempt_id: 'A3', resume_eligible: false }, attempts });
    await user.dblClick(button('Confirm controlled resume'));
    await screen.findByText('Run queued');
    expect(screen.getByLabelText('Attempt')).toHaveValue('A1');
    expect(api.startRun).toHaveBeenCalledTimes(1);
    expect(api.startRun).toHaveBeenCalledWith(run.run_id, {
      schema_version: 'run-start-v1', mode: 'resume', operation_key: expect.any(String),
      expected_run_revision: 3, parent_attempt_id: 'A2', cache_envelope_sha256: 'b'.repeat(64),
    });
  });

  it.each([
    { resume_eligible: false }, { revision: 0 }, { parent_attempt_id: null }, { parent_attempt_id: '' },
    { cache_envelope_sha256: null }, { cache_envelope_sha256: 'incomplete' },
  ])('does not infer a resume target from the last or selected attempt (%j)', async (change) => {
    const current = { ...retryable, ...change };
    api.getRun.mockResolvedValue({ run: current, attempts });
    renderWithProviders(<EvidenceWorkbench initialRun={current} />);
    await userEvent.setup().selectOptions(screen.getByLabelText('Attempt'), await screen.findByRole('option', { name: 'A1' }));
    expect(screen.getByText('Resume unavailable')).toBeVisible();
    expect(screen.queryByRole('button', { name: 'Resume same Run' })).toBeNull();
    expect(api.startRun).not.toHaveBeenCalled();
  });

  it.each([
    { revision: 4 }, { parent_attempt_id: 'A3' }, { cache_envelope_sha256: 'c'.repeat(64) }, { resume_eligible: false },
  ])('discards an open confirmation after reading a changed target (%j)', async (change) => {
    const user = userEvent.setup();
    const finish = delayRunRead();
    renderWithProviders(<EvidenceWorkbench initialRun={retryable} />);
    await user.click(button('Resume same Run'));
    await user.tab();
    expect(button('Confirm controlled resume')).toHaveFocus();
    const latest = { ...retryable, ...change };
    await finish(latest);
    expect(await screen.findByRole('alert')).toHaveTextContent(/run changed/i);
    expect(screen.queryByRole('dialog')).toBeNull();
    expect(api.startRun).not.toHaveBeenCalled();
    if (!latest.resume_eligible) {
      expect(screen.queryByRole('button', { name: 'Resume same Run' })).toBeNull();
      return;
    }
    await user.click(button('Resume same Run'));
    const dialog = screen.getByRole('dialog');
    expect(dialog).toHaveTextContent(`Revision ${latest.revision}`);
    expect(dialog).toHaveTextContent(latest.parent_attempt_id);
    expect(dialog).toHaveTextContent(latest.cache_envelope_sha256!);
    expect(api.startRun).not.toHaveBeenCalled();
    await user.click(button('Confirm controlled resume'));
    expect(api.startRun).toHaveBeenCalledTimes(1);
    expect(api.startRun).toHaveBeenCalledWith(run.run_id, expect.objectContaining({
      expected_run_revision: latest.revision, parent_attempt_id: latest.parent_attempt_id,
      cache_envelope_sha256: latest.cache_envelope_sha256,
    }));
  });

  it('blocks a click between a cache update and the next render', async () => {
    let client!: QueryClient;
    function Workbench() {
      client = useQueryClient();
      return <EvidenceWorkbench initialRun={retryable} />;
    }
    renderWithProviders(<Workbench />);
    await userEvent.setup().click(button('Resume same Run'));
    const confirm = button('Confirm controlled resume');
    await act(async () => {
      client.setQueryData(['run', run.run_id], { run: { ...retryable, revision: 4 } });
      confirm.click();
    });
    expect(screen.getByRole('alert')).toHaveTextContent(/run changed/i);
    expect(api.startRun).not.toHaveBeenCalled();
  });

  it('reports a conflict immediately and waits for one fresh read without resubmitting', async () => {
    const user = userEvent.setup();
    api.startRun.mockRejectedValueOnce(new ApiError(409, 'REVISION_CONFLICT', 'REVISION_CONFLICT'));
    renderWithProviders(<EvidenceWorkbench initialRun={retryable} />);
    await user.click(button('Resume same Run'));
    api.getRun.mockClear();
    const finish = delayRunRead();
    await user.click(button('Confirm controlled resume'));
    const status = within(screen.getByRole('region', { name: 'Run status' }));
    expect(await status.findByRole('alert')).toHaveTextContent(/409 REVISION_CONFLICT.*review/i);
    expect(status.getByText('Refreshing run…')).toBeVisible();
    expect(screen.queryByRole('dialog')).toBeNull();
    expect(button('Resume same Run')).toBeDisabled();
    await user.click(button('Resume same Run'));
    await finish({ ...retryable, revision: 4, resume_eligible: false, resume_reasons: ['CACHE_UNAVAILABLE'] });
    await status.findByText('Revision 4');
    expect(screen.queryByRole('button', { name: 'Resume same Run' })).toBeNull();
    expect(status.getByRole('alert')).toHaveTextContent('REVISION_CONFLICT');
    expect(api.getRun).toHaveBeenCalledTimes(1);
    expect(api.startRun).toHaveBeenCalledTimes(1);
  });
});

describe('Run cancellation', () => {
  const running: RunRecord = { ...run, state: 'running', revision: 4, resume_eligible: false };
  const button = (name: string) => screen.getByRole('button', { name });

  beforeEach(() => {
    vi.clearAllMocks();
    vi.useFakeTimers({ toFake: ['setInterval', 'clearInterval'] });
    api.getRunTaskEvidence.mockImplementation(emptyEvidence);
  });
  afterEach(() => { vi.useRealTimers(); });

  async function openCancellation(initialRun = running) {
    const user = userEvent.setup();
    api.getRun.mockResolvedValue({ run: initialRun });
    renderWithProviders(<EvidenceWorkbench initialRun={initialRun} />);
    await user.click(button('Cancel'));
    expect(api.cancelRun).not.toHaveBeenCalled();
    return user;
  }

  async function poll(next: RunRecord) {
    api.getRun.mockResolvedValue({ run: next });
    await act(async () => { await vi.advanceTimersByTimeAsync(3_000); });
  }

  it.each(['click', 'keyboard'])('ignores the opening double-click on Confirm and accepts a new %s action', async (input) => {
    api.cancelRun.mockResolvedValue({ run: running });
    const user = await openCancellation();
    const confirm = button('Confirm cancellation');
    fireEvent.click(confirm, { detail: 2 });
    expect(confirm).toBeVisible();
    expect(api.cancelRun).not.toHaveBeenCalled();

    if (input === 'click') await user.click(confirm);
    else {
      await user.tab();
      await user.keyboard('{Enter}');
    }
    expect(api.cancelRun).toHaveBeenCalledTimes(1);
    expect(api.cancelRun).toHaveBeenCalledWith(running.run_id, {
      expected_run_revision: 4, reason: 'Researcher confirmed cancellation in Run Console.',
    });
  });

  it.each([
    ['planned', 'Start run'],
    ['created', 'Check readiness'],
    ['retryable', 'Resume same Run'],
    ['running', 'Cancel'],
  ] as const)('blocks the second click on %s controls after a fast cancellation error', async (state, name) => {
    const current = {
      ...running, state, resume_eligible: state === 'retryable',
      active_attempt_id: state === 'running' ? 'attempt-2' : null,
      parent_attempt_id: state === 'retryable' ? 'attempt-1' : null,
    };
    api.cancelRun.mockRejectedValue(state === 'created'
      ? new Error('Connection lost') : new ApiError(409, 'REVISION_CONFLICT', 'Conflict'));
    const user = await openCancellation(current);
    api.getRun.mockResolvedValue({ run: { ...current, revision: 5 } });
    await user.click(button('Confirm cancellation'));
    await screen.findByText('Revision 5');
    const target = await screen.findByRole('button', { name });
    await waitFor(() => expect(target).toBeEnabled());
    await act(async () => { fireEvent.click(target, { detail: 2 }); });
    expect(api.startRun).not.toHaveBeenCalled();
    expect(api.triggerPreflight).not.toHaveBeenCalled();
    expect(screen.queryByRole('dialog')).toBeNull();
    expect(api.cancelRun).toHaveBeenCalledTimes(1);
  });

  it('prevents the second press from opening the underlying attempt selector', async () => {
    api.cancelRun.mockRejectedValue(new ApiError(409, 'REVISION_CONFLICT', 'Conflict'));
    const user = await openCancellation();
    await user.click(button('Confirm cancellation'));
    await screen.findByRole('alert');
    const attempt = screen.getByLabelText('Attempt');
    expect(fireEvent.mouseDown(attempt, { detail: 2 })).toBe(false);
    expect(fireEvent.click(attempt, { detail: 2 })).toBe(false);
    await user.selectOptions(attempt, 'attempt-1');
    expect(attempt).toHaveValue('attempt-1');
  });

  it('reports a revision conflict while the single run refresh is still pending', async () => {
    api.cancelRun.mockRejectedValue(new ApiError(409, 'REVISION_CONFLICT', 'Conflict'));
    const user = await openCancellation();
    let finish!: (result: { run: RunRecord }) => void;
    const refresh = new Promise<{ run: RunRecord }>((resolve) => { finish = resolve; });
    api.getRun.mockClear().mockReturnValueOnce(refresh);
    await user.click(button('Confirm cancellation'));
    const status = within(screen.getByRole('region', { name: 'Run status' }));
    expect(await status.findByRole('alert')).toHaveTextContent(/409 REVISION_CONFLICT.*review the latest/i);
    expect(status.getByText('Revision 4')).toBeVisible();
    expect(button('Refreshing run…')).toBeDisabled();
    const latest = { ...running, revision: 5 };
    await poll(latest);
    expect(status.getByRole('alert')).toHaveTextContent('REVISION_CONFLICT');
    await act(async () => { finish({ run: latest }); await refresh; });
    expect(await status.findByText('Revision 5')).toBeVisible();
    expect(await status.findByRole('button', { name: 'Cancel' })).toBeEnabled();
    expect(api.getRun).toHaveBeenCalledTimes(1);
    expect(api.cancelRun).toHaveBeenCalledTimes(1);
  });

  it.each([
    [new ApiError(409, 'REVISION_CONFLICT', 'REVISION_CONFLICT'), /409 REVISION_CONFLICT.*review the latest/i],
    [new ApiError(409, 'PUBLISH_IN_PROGRESS', 'PUBLISH_IN_PROGRESS'), /409 PUBLISH_IN_PROGRESS.*publication/i],
    [new ApiError(409, 'OTHER_CONFLICT', 'PUBLISH_IN_PROGRESS'), /409.*could not confirm cancellation/i],
    [new Error('Connection lost'), /could not confirm cancellation/i],
  ])('shows the cancellation outcome by the run controls and never resubmits (%s)', async (error, message) => {
    api.cancelRun.mockRejectedValue(error);
    const user = await openCancellation();
    const publishing = error instanceof ApiError && error.code === 'PUBLISH_IN_PROGRESS';
    const latest: RunRecord = { ...running, revision: 5, state: publishing ? 'publishing' : 'running' };
    api.getRun.mockResolvedValue({ run: latest });
    await user.click(button('Confirm cancellation'));
    const alert = await screen.findByRole('alert');
    expect(alert).toHaveTextContent(message);
    expect(screen.getByRole('region', { name: 'Run status' })).toContainElement(alert);
    expect(screen.queryByRole('dialog')).toBeNull();
    if (!publishing) expect(alert).not.toHaveTextContent(/publish|publication/i);
    expect(await screen.findByText('Revision 5')).toBeVisible();
    expect(screen.getByText(publishing ? 'Publishing results' : 'Computing')).toBeVisible();
    await poll(latest);
    expect(api.cancelRun).toHaveBeenCalledTimes(1);
    expect(api.cancelRun).toHaveBeenCalledWith(running.run_id, expect.objectContaining({ expected_run_revision: 4 }));
  });

  it.each([
    { ...running, revision: 5 },
    { ...running, active_attempt_id: 'attempt-3' },
  ])('requires a new confirmation after polling revision $revision and active attempt $active_attempt_id', async (next) => {
    api.cancelRun.mockResolvedValue({ run: next });
    const user = await openCancellation();
    await user.tab();
    expect(button('Confirm cancellation')).toHaveFocus();
    await poll(next);
    const review = await screen.findByRole('button', { name: 'Review run' });
    expect(review).toHaveFocus();
    expect(within(screen.getByRole('dialog')).getByRole('alert')).toHaveTextContent(/run changed/i);
    expect(screen.queryByRole('button', { name: 'Confirm cancellation' })).toBeNull();
    await user.click(review);
    await user.click(button('Cancel'));
    const current = screen.getByRole('dialog');
    expect(current).toHaveTextContent(`Revision ${next.revision}`);
    expect(current).toHaveTextContent(next.active_attempt_id ?? 'None');
    expect(api.cancelRun).not.toHaveBeenCalled();
    await user.click(button('Confirm cancellation'));
    expect(api.cancelRun).toHaveBeenCalledTimes(1);
    expect(api.cancelRun).toHaveBeenCalledWith(running.run_id, {
      expected_run_revision: next.revision, reason: 'Researcher confirmed cancellation in Run Console.',
    });
  });

  it.each([false, true])('waits for server confirmation of the terminal state (lost reply: %s)', async (lostReply) => {
    const cancelling: RunRecord = { ...running, state: 'cancelling', revision: 5 };
    if (lostReply) api.cancelRun.mockRejectedValue(new Error('Connection lost'));
    else api.cancelRun.mockResolvedValue({ run: cancelling });
    const user = await openCancellation();
    api.getRun.mockResolvedValue({ run: cancelling });
    await user.dblClick(button('Confirm cancellation'));
    expect(await screen.findByText('Run cancelling')).toBeVisible();
    expect(screen.queryByText('Run cancelled')).toBeNull();
    await poll({ ...cancelling, state: 'cancelled', revision: 6, active_attempt_id: null });
    expect(await screen.findByText('Run cancelled')).toBeVisible();
    expect(screen.queryByRole('button', { name: 'Cancel' })).toBeNull();
    expect(screen.queryByRole('alert')).toBeNull();
    expect(api.cancelRun).toHaveBeenCalledTimes(1);
  });
});

describe('Task evidence availability', () => {
  const emptyPage: TaskEvidenceResponse = {
    run_id: run.run_id, attempt_id: failed.attempt_id, items: [], complete: true, next_cursor: null, issues: [],
  };
  const missing: TaskEvidenceResponse = {
    ...emptyPage, complete: false, issues: [{ code: 'TRACE_UNAVAILABLE', severity: 'error', message: 'Missing trace' }],
  };
  const first: TaskEvidenceResponse = {
    ...emptyPage, complete: false, next_cursor: '100',
    items: [{ ...failed, task_key: 'first', sample_id: 'S1', sample_attribution: 'TAG' }],
  };
  const button = (name: string) => screen.getByRole('button', { name });
  const noMatch = 'No evidence matches these filters.';

  beforeEach(() => {
    vi.clearAllMocks();
    api.getRunTaskEvidence.mockReset();
    api.getRun.mockResolvedValue({ run });
  });

  async function expectUnavailable() {
    expect(await screen.findByRole('alert')).toHaveTextContent('Task evidence unavailable for this attempt.');
    expect(screen.queryByText(noMatch)).toBeNull();
    expect(screen.queryByText(/loaded tasks/)).toBeNull();
    expect(screen.queryByRole('table')).toBeNull();
    expect(screen.queryByRole('button', { name: 'Load more evidence' })).toBeNull();
  }

  function GrantedTask() {
    const { grant } = useAgentContext();
    const { search } = useLocation();
    return <>
      <span data-testid="granted-task">{grant?.kind === 'evidence' && grant.task_key}</span>
      <span data-testid="run-search">{search}</span>
    </>;
  }

  function evidenceClient(retry: number | false = 1) {
    return new QueryClient({
      defaultOptions: { queries: { staleTime: 15_000, refetchOnWindowFocus: false, retry, retryDelay: 0 } },
    });
  }

  function renderCachedWorkbench(initialRun = run, attempts?: { attempt_id: string }[]) {
    const client = evidenceClient();
    if (attempts) client.setQueryData(['run', initialRun.run_id], { run: initialRun, attempts });
    render(
      <QueryClientProvider client={client}>
        <MemoryRouter><AgentProvider><EvidenceWorkbench initialRun={initialRun} /><GrantedTask /></AgentProvider></MemoryRouter>
      </QueryClientProvider>,
    );
    return userEvent.setup();
  }

  async function visitFailedFilter(items = first.items) {
    const all: TaskEvidenceResponse = items.length ? first : {
      ...first, items: [{ ...first.items[0], execution: 'SUCCEEDED', exit_status: 0 }],
    };
    api.getRunTaskEvidence.mockResolvedValueOnce(all).mockResolvedValueOnce({ ...emptyPage, items });
    const user = renderCachedWorkbench();
    await screen.findByText(/more available/);
    await user.click(button('Show failed'));
    await screen.findByText(items.length ? '1 of 1 loaded tasks' : noMatch);
    return user;
  }

  function delayEvidenceRead() {
    let finish!: (result: TaskEvidenceResponse | Error) => void;
    api.getRunTaskEvidence.mockReturnValueOnce(new Promise((resolve, reject) => {
      finish = result => result instanceof Error ? reject(result) : resolve(result);
    }));
    return (result: TaskEvidenceResponse | Error) => act(async () => { finish(result); });
  }

  describe('Run detail links', () => {
    const history = { ...run, state: 'retryable', active_attempt_id: null, parent_attempt_id: 'A2' };
    const task = { ...failed, task_key: '17', attempt_id: 'A1', exit_status: 23 };
    const page = { ...emptyPage, attempt_id: 'A1', items: [task] };
    const partial = { ...page, complete: false, next_cursor: '100', items: [{ ...task, task_key: '1', process: 'First' }] };
    const link = '?view=evidence&attempt=A1&task=17';
    const search = () => screen.getByTestId('run-search').textContent;
    const grant = () => screen.getByTestId('granted-task').textContent;

    function open(search = link, client = evidenceClient(false)) {
      render(
        <QueryClientProvider client={client}>
          <MemoryRouter initialEntries={['/runs/run-1' + search]}>
            <AgentProvider>
              <Routes><Route path="/runs/:runId" element={<RunDetailPage />} /></Routes>
              <GrantedTask />
            </AgentProvider>
          </MemoryRouter>
        </QueryClientProvider>,
      );
      return userEvent.setup();
    }

    beforeEach(() => {
      api.getRun.mockResolvedValue({ run: history, attempts: [{ attempt_id: 'A1' }, { attempt_id: 'A2' }] });
    });
    afterEach(() => {
      expect(api.startRun).not.toHaveBeenCalled();
      expect(api.triggerPreflight).not.toHaveBeenCalled();
      expect(api.cancelRun).not.toHaveBeenCalled();
      expect(api.listRunLogs).not.toHaveBeenCalled();
    });

    it('round-trips only the attempt and task under the evidence view, and keeps the attempt on close', async () => {
      api.getRunTaskEvidence.mockResolvedValueOnce({ ...emptyPage, attempt_id: 'A2' }).mockResolvedValueOnce(page);
      const user = open('?view=evidence');
      const attempt = await screen.findByLabelText('Attempt');
      expect(attempt).toHaveValue('A2');
      expect(search()).toBe('?view=evidence');
      await user.selectOptions(attempt, 'A1');
      expect(search()).toBe('?view=evidence&attempt=A1');
      await user.click(await screen.findByRole('button', { name: 'UNASSIGNED FQC FAILED' }));
      expect(search()).toBe(link);
      expect(grant()).toBe('17');
      await user.click(button('Close task inspector'));
      expect(search()).toBe('?view=evidence&attempt=A1');
      expect(grant()).toBe('');
      expect(screen.queryByLabelText('Task Inspector')).toBeNull();
      expect(api.getRunTaskEvidence).toHaveBeenCalledTimes(2);
    });

    it('waits for the actual cursor and row before granting a linked task', async () => {
      api.getRunTaskEvidence.mockResolvedValueOnce(partial);
      const finish = delayEvidenceRead();
      const user = open();
      await screen.findByText(/Load more evidence to continue looking/);
      expect(screen.getByLabelText('Attempt')).toHaveValue('A1');
      expect(api.getRunTaskEvidence).toHaveBeenCalledTimes(1);
      expect(api.getRunTaskEvidence).toHaveBeenCalledWith('run-1', { attempt_id: 'A1', cursor: undefined, execution: undefined });
      await user.click(button('Load more evidence'));
      expect(api.getRunTaskEvidence).toHaveBeenLastCalledWith('run-1', { attempt_id: 'A1', cursor: '100', execution: undefined });
      expect(grant()).toBe('');
      expect(screen.queryByLabelText('Task Inspector')).toBeNull();
      await finish(page);
      const inspector = within(await screen.findByLabelText('Task Inspector'));
      expect(inspector.getByText('23')).toBeVisible();
      expect(inspector.getByText('A1')).toBeVisible();
      expect(grant()).toBe('17');
      expect(search()).toBe(link);
    });

    it('retains a pending link for an explicit retry after a lost continuation', async () => {
      api.getRunTaskEvidence.mockResolvedValueOnce(partial).mockRejectedValueOnce(new TypeError('Offline')).mockResolvedValueOnce(page);
      const user = open();
      await user.click(await screen.findByRole('button', { name: 'Load more evidence' }));
      expect(await screen.findByRole('alert')).toHaveTextContent(/try again/);
      expect(search()).toBe(link);
      expect(grant()).toBe('');
      await user.click(button('Load more evidence'));
      await screen.findByLabelText('Task Inspector');
      expect(grant()).toBe('17');
      expect(api.getRunTaskEvidence.mock.calls.map(([, params]) => params.cursor)).toEqual([undefined, '100', '100']);
    });

    it.each([
      { outcome: 'success', result: page },
      { outcome: 'denial', result: new ApiError(403, 'SCOPE_INSUFFICIENT', 'Access denied') },
    ])('ignores a late $outcome after switching to the other attempt with task 17', async ({ result }) => {
      api.getRunTaskEvidence.mockResolvedValueOnce(partial);
      const finish = delayEvidenceRead();
      api.getRunTaskEvidence.mockResolvedValueOnce({
        ...page, attempt_id: 'A2', items: [{ ...task, attempt_id: 'A2', execution: 'SUCCEEDED', exit_status: 0 }],
      });
      const user = open();
      await user.click(await screen.findByRole('button', { name: 'Load more evidence' }));
      await user.selectOptions(screen.getByLabelText('Attempt'), 'A2');
      const cell = await screen.findByRole('button', { name: 'UNASSIGNED FQC SUCCEEDED' });
      expect(search()).toBe('?view=evidence&attempt=A2');
      expect(screen.queryByLabelText('Task Inspector')).toBeNull();
      expect(grant()).toBe('');
      await user.click(cell);
      await finish(result);
      expect(search()).toBe('?view=evidence&attempt=A2&task=17');
      expect(screen.getByLabelText('Task Inspector')).toHaveTextContent('A2');
      expect(screen.queryByText('23')).toBeNull();
      expect(grant()).toBe('17');
    });

    it.each(['?task=17', '?attempt=A3&task=17', '?attempt=A1&task=', '?attempt=A1&task=../17',
      '?attempt=A2&attempt=A1&task=17', '?attempt=A1&task=17&task=2'])('refuses an invalid link %s without a default lookup', async value => {
      open(value);
      expect(await screen.findByRole('alert')).toHaveTextContent(/invalid for this run/);
      expect(api.getRunTaskEvidence).not.toHaveBeenCalled();
      expect(grant()).toBe('');
    });

    it('returns to the default only when the user clears an invalid attempt link', async () => {
      api.getRunTaskEvidence.mockResolvedValue({ ...page, attempt_id: 'A2', items: [{ ...task, attempt_id: 'A2' }] });
      api.getRun.mockResolvedValueOnce({ run: history, attempts: [{ attempt_id: 'A2' }] });
      const user = open();
      await screen.findByRole('alert');
      expect(search()).toBe('?view=evidence&attempt=A1');
      expect(api.getRunTaskEvidence).not.toHaveBeenCalled();
      await user.click(button('Clear link'));
      await screen.findByRole('table');
      expect(search()).toBe('?view=evidence');
      expect(screen.getByLabelText('Attempt')).toHaveValue('A2');
      expect(screen.queryByLabelText('Task Inspector')).toBeNull();
      expect(grant()).toBe('');
    });

    it('clears an exhausted target and requires a new selection after the key reappears', async () => {
      api.getRunTaskEvidence.mockResolvedValueOnce(partial).mockResolvedValueOnce({ ...page, items: [] }).mockResolvedValueOnce(page);
      const user = open();
      await user.click(await screen.findByRole('button', { name: 'Load more evidence' }));
      await screen.findByText(/selected task was not found/);
      expect(search()).toBe('?view=evidence&attempt=A1');
      await user.click(button('Failed (1)'));
      const cell = await screen.findByRole('button', { name: 'UNASSIGNED FQC FAILED' });
      expect(grant()).toBe('');
      expect(screen.queryByLabelText('Task Inspector')).toBeNull();
      await user.click(cell);
      expect(search()).toBe(link);
      expect(grant()).toBe('17');
    });

    it.each([
      { reason: 'unavailable trace', result: { ...missing, attempt_id: 'A1' } },
      { reason: 'foreign run', result: { ...page, run_id: 'run-2' } },
      { reason: 'foreign page', result: { ...page, attempt_id: 'A2' } },
      { reason: 'foreign row', result: { ...page, items: [{ ...task, attempt_id: 'A2' }] } },
    ])('does not select or grant a key from $reason', async ({ result }) => {
      api.getRunTaskEvidence.mockResolvedValueOnce(result);
      open();
      await expectUnavailable();
      expect(search()).toBe('?view=evidence&attempt=A1');
      expect(screen.queryByLabelText('Task Inspector')).toBeNull();
      expect(grant()).toBe('');
    });

    it.each(['run', 'evidence'])('distinguishes loss of %s access from a missing task', async scope => {
      const denied = new ApiError(403, 'SCOPE_INSUFFICIENT', 'Access denied');
      (scope === 'run' ? api.getRun : api.getRunTaskEvidence).mockRejectedValueOnce(denied);
      open();
      expect(await screen.findByRole('alert')).toHaveTextContent(/don’t have access/);
      expect(api.getRunTaskEvidence).toHaveBeenCalledTimes(scope === 'run' ? 0 : 1);
      expect(screen.queryByLabelText('Task Inspector')).toBeNull();
      expect(grant()).toBe('');
    });

    it('does not substitute the last attempt when a listed attempt is no longer available', async () => {
      api.getRunTaskEvidence.mockRejectedValueOnce(new ApiError(404, 'NOT_FOUND', 'Missing attempt'));
      open();
      expect(await screen.findByRole('alert')).toHaveTextContent(/attempt is no longer available/);
      expect(api.getRunTaskEvidence).toHaveBeenCalledTimes(1);
      expect(search()).toBe('?view=evidence&attempt=A1');
      expect(grant()).toBe('');
    });

    function expectWithdrawn() {
      expect(search()).toBe('?view=evidence&attempt=A1');
      expect(grant()).toBe('');
      expect(screen.queryByRole('table')).toBeNull();
      expect(screen.queryByLabelText('Task Inspector')).toBeNull();
      expect(screen.queryByRole('button', { name: /Open Full Log|Open Attempt Logs/ })).toBeNull();
    }

    it('keeps the published result available while refreshing and after losing the task evidence', async () => {
      const client = evidenceClient(false);
      const published = {
        ...history, state: 'succeeded', last_attempt_id: 'A1', current_generation_id: 'gen-1',
        parent_attempt_id: null, resume_eligible: false,
      };
      api.getRun.mockResolvedValue({ run: published, attempts: [{ attempt_id: 'A1' }] });
      api.getRunTaskEvidence.mockResolvedValueOnce({ ...page, items: [{ ...task, execution: 'SUCCEEDED', exit_status: 0 }] });
      const finish = delayEvidenceRead();
      open(link, client);
      await screen.findByLabelText('Task Inspector');
      expect(grant()).toBe('17');
      const results = screen.getByRole('link', { name: 'View result files' });
      expect(results).toHaveAttribute('href', '/runs/run-1?view=handoff');
      await act(async () => { void client.refetchQueries({ queryKey: ['task-evidence'] }); });
      await screen.findByText('Loading tasks…');
      expect(screen.queryByRole('table')).toBeNull();
      expect(screen.queryByLabelText('Task Inspector')).toBeNull();
      expect(grant()).toBe('');
      expect(search()).toBe(link);
      expect(results).toBeVisible();
      await finish({ ...missing, attempt_id: 'A1' });
      await expectUnavailable();
      await waitFor(expectWithdrawn);
      expect(screen.getByText('Results published')).toBeVisible();
      expect(results).toBeVisible();
      expect(screen.getByText('gen-1')).toBeInTheDocument();
      expect(screen.queryByRole('button', { name: 'Resume same Run' })).toBeNull();
    });

    async function loadLinkedSecondPage() {
      const client = evidenceClient();
      api.getRunTaskEvidence.mockResolvedValueOnce(partial).mockResolvedValueOnce({ ...page, complete: false, next_cursor: '200' });
      const user = open(link, client);
      await user.click(await screen.findByRole('button', { name: 'Load more evidence' }));
      expect(await screen.findByLabelText('Task Inspector')).toHaveTextContent('23');
      expect(grant()).toBe('17');
      return { client, user };
    }

    it.each([1, 2])('stops a cancelled refetch at page %i and keeps the newly selected task', async pendingPage => {
      const { client, user } = await loadLinkedSecondPage();
      if (pendingPage === 2) api.getRunTaskEvidence.mockResolvedValueOnce(partial);
      const finishOldPage = delayEvidenceRead();
      await act(async () => { void client.refetchQueries({ queryKey: ['task-evidence'] }); });
      expect(api.getRunTaskEvidence).toHaveBeenLastCalledWith('run-1', {
        attempt_id: 'A1', execution: undefined, cursor: pendingPage === 1 ? undefined : '100',
      });

      const gone = new ApiError(404, 'NOT_FOUND', 'Missing attempt');
      api.getRunTaskEvidence.mockRejectedValueOnce(new ApiError(403, 'SCOPE_INSUFFICIENT', 'Access denied'))
        .mockResolvedValueOnce({ ...page, items: [{ ...task, task_key: '119', exit_status: 61 }] })
        .mockRejectedValue(gone);
      await user.selectOptions(screen.getByLabelText('Execution status'), 'SUCCEEDED');
      expect(await screen.findByRole('alert')).toHaveTextContent(/don’t have access/);
      await waitFor(expectWithdrawn);
      await user.click(button('Show failed'));
      await user.click(await screen.findByRole('button', { name: 'UNASSIGNED FQC FAILED' }));
      expect(grant()).toBe('119');

      await finishOldPage(pendingPage === 1 ? partial : gone);
      const cursors = api.getRunTaskEvidence.mock.calls.map(([, params]) => params.cursor).filter(Boolean);
      expect(cursors).toEqual(pendingPage === 1 ? ['100'] : ['100', '100']);
      expect(search()).toBe('?view=evidence&attempt=A1&task=119');
      expect(screen.getByLabelText('Task Inspector')).toHaveTextContent('61');
      expect(button('.command.err · Open Full Log')).toBeEnabled();
      expect(grant()).toBe('119');
      expect(screen.queryByRole('alert')).toBeNull();
    });

    it('does not start the next page if cancellation lands between pages of a refetch', async () => {
      const { client, user } = await loadLinkedSecondPage();
      let release!: () => void;
      const gate = new Promise<void>(resolve => { release = resolve; });
      api.getRunTaskEvidence
        .mockImplementationOnce(async () => { await gate; return partial; })
        .mockImplementationOnce(async () => { await gate; throw new ApiError(403, 'SCOPE_INSUFFICIENT', 'Access denied'); });
      await act(async () => { void client.refetchQueries({ queryKey: ['task-evidence'] }); });
      await user.click(button('Show failed'));
      await screen.findByText('Loading tasks…');
      // Settle both reads together so the denial follows the first page before the next fetch.
      await act(async () => { release(); });
      await waitFor(expectWithdrawn);
      expect(api.getRunTaskEvidence).toHaveBeenCalledTimes(4);
    });

    it('blocks pagination while rechecking page two and applies its denial to the cached filter', async () => {
      const { client, user } = await loadLinkedSecondPage();
      // Make only All tasks stale before visiting FAILED.
      await client.invalidateQueries({ queryKey: ['task-evidence'], refetchType: 'none' });
      api.getRunTaskEvidence.mockResolvedValueOnce(page).mockResolvedValueOnce(partial);
      const finish = delayEvidenceRead();
      api.getRunTaskEvidence.mockRejectedValue(new ApiError(503, 'UNAVAILABLE', 'Try later'));
      await user.click(button('Show failed'));
      await screen.findByText('1 of 1 loaded tasks');
      await user.click(button('All tasks'));
      await waitFor(() => expect(api.getRunTaskEvidence).toHaveBeenCalledTimes(5));
      const more = button('Load more evidence');
      expect(more).toBeDisabled();
      await user.click(more);
      expect(api.getRunTaskEvidence.mock.calls.map(([, params]) => params.cursor)).toEqual([undefined, '100', undefined, undefined, '100']);

      await finish(new ApiError(403, 'SCOPE_INSUFFICIENT', 'Access denied'));
      expect(await screen.findByRole('alert')).toHaveTextContent(/don’t have access/);
      await waitFor(expectWithdrawn);
      await user.click(button('Show failed'));
      await waitFor(() => expect(client.isFetching()).toBe(0));
      expect(api.getRunTaskEvidence).toHaveBeenCalledTimes(7);
      expect(api.getRunTaskEvidence).toHaveBeenLastCalledWith('run-1', { attempt_id: 'A1', execution: 'FAILED', cursor: undefined });
      expect(screen.getByRole('alert')).toHaveTextContent(/don’t have access/);
      expectWithdrawn();
    });

    it('ignores a click before the refetch renders and uses the refreshed cursor on the next click', async () => {
      const { client, user } = await loadLinkedSecondPage();
      api.getRunTaskEvidence.mockResolvedValueOnce(partial);
      const finish = delayEvidenceRead();
      const more = button('Load more evidence');
      await act(async () => {
        void client.refetchQueries({ queryKey: ['task-evidence'] });
        expect(more).toBeEnabled();
        more.click();
      });
      expect(api.getRunTaskEvidence.mock.calls.map(([, params]) => params.cursor)).toEqual([undefined, '100', undefined, '100']);
      await finish({ ...page, items: [{ ...task, exit_status: 42 }], complete: false, next_cursor: '250' });
      await screen.findByText('42');
      expect(api.getRunTaskEvidence).toHaveBeenCalledTimes(4);
      api.getRunTaskEvidence.mockResolvedValueOnce({ ...page, items: [] });
      await user.click(button('Load more evidence'));
      await screen.findByText('2 of 2 loaded tasks');
      expect(api.getRunTaskEvidence).toHaveBeenLastCalledWith('run-1', { attempt_id: 'A1', execution: undefined, cursor: '250' });
      expect(search()).toBe(link);
      expect(grant()).toBe('17');
    });

    async function continueAfterVisitingFailed(client: QueryClient) {
      const user = open(link, client);
      await screen.findByLabelText('Task Inspector');
      await user.click(button('Show failed'));
      await screen.findByText('1 of 1 loaded tasks');
      await user.click(button('All tasks'));
      await user.click(button('Load more evidence'));
      return user;
    }

    it.each([401, 403, 404, 410])('keeps a %i continuation failure across a transient error on a cached filter', async status => {
      const client = evidenceClient();
      const message = status === 401 || status === 403 ? /don’t have access/ : /attempt is no longer available/;
      const transient = status === 401 ? new TypeError('Offline') : new ApiError(503, 'UNAVAILABLE', 'Try later');
      api.getRunTaskEvidence.mockResolvedValueOnce({ ...partial, items: [task] })
        .mockResolvedValueOnce(page).mockRejectedValueOnce(new ApiError(status, 'REJECTED', 'Rejected'))
        .mockRejectedValue(transient);
      const user = await continueAfterVisitingFailed(client);
      await waitFor(() => expect(client.isFetching()).toBe(0));
      expect(await screen.findByRole('alert')).toHaveTextContent(message);
      await waitFor(expectWithdrawn);
      expect(api.getRunTaskEvidence).toHaveBeenCalledTimes(3);
      await user.click(button('Show failed'));
      expectWithdrawn();
      expect(api.getRunTaskEvidence).toHaveBeenLastCalledWith('run-1', { attempt_id: 'A1', execution: 'FAILED', cursor: undefined });
      await waitFor(() => expect(client.isFetching()).toBe(0));
      expect(screen.getByRole('alert')).toHaveTextContent(message);
      expectWithdrawn();
    });

    it('withdraws the visible cached filter on late loss, including after recovery', async () => {
      const loaded = { ...partial, items: [task] };
      api.getRunTaskEvidence.mockResolvedValueOnce(loaded).mockResolvedValueOnce(page);
      const finish = delayEvidenceRead();
      const user = await continueAfterVisitingFailed(evidenceClient());
      await user.click(button('Show failed'));
      expect(screen.getByLabelText('Task Inspector')).toHaveTextContent('23');
      expect(grant()).toBe('17');
      await finish(new ApiError(403, 'SCOPE_INSUFFICIENT', 'Access denied'));
      expect(await screen.findByRole('alert')).toHaveTextContent(/don’t have access/);
      await waitFor(expectWithdrawn);
      expect(api.getRunTaskEvidence).toHaveBeenCalledTimes(3);

      api.getRunTaskEvidence.mockResolvedValueOnce(loaded).mockResolvedValueOnce(page);
      const finishAgain = delayEvidenceRead();
      await user.click(button('All tasks'));
      await screen.findByText(/more available/);
      expect(api.getRunTaskEvidence).toHaveBeenLastCalledWith('run-1', { attempt_id: 'A1', execution: undefined, cursor: undefined });
      await user.click(button('Show failed'));
      await screen.findByText('1 of 1 loaded tasks');
      expect(screen.queryByLabelText('Task Inspector')).toBeNull();
      expect(grant()).toBe('');
      await user.click(button('All tasks'));
      await user.click(button('UNASSIGNED FQC FAILED'));
      await user.click(button('Load more evidence'));
      await user.click(button('Show failed'));
      expect(grant()).toBe('17');
      await finishAgain(new ApiError(404, 'NOT_FOUND', 'Missing attempt'));
      expect(await screen.findByRole('alert')).toHaveTextContent(/attempt is no longer available/);
      await waitFor(expectWithdrawn);
      expect(api.getRunTaskEvidence).toHaveBeenCalledTimes(6);
    });

    it('still retries a 503 and allows manual continuation from the same cursor', async () => {
      const error = new ApiError(503, 'UNAVAILABLE', 'Try later');
      api.getRunTaskEvidence.mockResolvedValueOnce({ ...partial, items: [task] })
        .mockRejectedValueOnce(error).mockRejectedValueOnce(error).mockResolvedValueOnce({ ...page, items: [] });
      const user = open(link, evidenceClient());
      await user.click(await screen.findByRole('button', { name: 'Load more evidence' }));
      expect(await screen.findByRole('alert')).toHaveTextContent(/try again/);
      expect(search()).toBe(link);
      expect(grant()).toBe('17');
      expect(screen.getByLabelText('Task Inspector')).toHaveTextContent('23');
      await user.click(button('Load more evidence'));
      await screen.findByText('1 of 1 loaded tasks');
      expect(grant()).toBe('17');
      expect(api.getRunTaskEvidence.mock.calls.map(([, params]) => params.cursor)).toEqual([undefined, '100', '100', '100']);
    });

    it('keeps a new selection when a filter cancelled by the earlier denial settles late', async () => {
      api.getRunTaskEvidence.mockResolvedValueOnce({ ...partial, items: [task] });
      const finishMore = delayEvidenceRead();
      const finishFilter = delayEvidenceRead();
      api.getRunTaskEvidence.mockResolvedValueOnce({ ...page, items: [{ ...task, task_key: '18', exit_status: 42 }] });
      const user = open(link, evidenceClient());
      await user.click(await screen.findByRole('button', { name: 'Load more evidence' }));
      await user.click(button('Show failed'));
      await screen.findByText('Loading tasks…');
      await finishMore(new ApiError(403, 'SCOPE_INSUFFICIENT', 'Access denied'));
      await waitFor(expectWithdrawn);
      await user.click(button('All tasks'));
      await user.click(await screen.findByRole('button', { name: 'UNASSIGNED FQC FAILED' }));
      await finishFilter(new ApiError(404, 'NOT_FOUND', 'Missing attempt'));
      expect(search()).toBe('?view=evidence&attempt=A1&task=18');
      expect(screen.getByLabelText('Task Inspector')).toHaveTextContent('42');
      expect(grant()).toBe('18');
    });
  });

  it('allows only explicit attempts once the server resolves the initial unknown attempt', async () => {
    const unknown = { ...run, active_attempt_id: null, parent_attempt_id: null };
    const resolveAttempt = delayEvidenceRead();
    const resolvePage = delayEvidenceRead();
    const user = renderCachedWorkbench(unknown);
    const attempt = screen.getByLabelText('Attempt');
    expect(attempt).toHaveValue('');
    await resolveAttempt(first);
    await waitFor(() => expect(api.getRunTaskEvidence).toHaveBeenCalledTimes(2));
    expect(attempt).toHaveValue(failed.attempt_id);
    await resolvePage(first);
    await user.click(await screen.findByRole('button', { name: 'S1 FQC FAILED' }));
    expect(within(attempt).queryByRole('option', { name: 'Select…' })).toBeNull();
    expect(screen.getByTestId('granted-task')).toHaveTextContent('first');
    expect(api.getRunTaskEvidence.mock.calls.map(([, params]) => params.attempt_id)).toEqual([undefined, failed.attempt_id]);
  });

  it('applies late initial trace loss to current and cached filters of only the resolved attempt', async () => {
    const unknown = { ...run, active_attempt_id: null, parent_attempt_id: null };
    const earlier = { ...first.items[0], attempt_id: 'attempt-1', process: 'Earlier' };
    const resolveAttempt = delayEvidenceRead();
    api.getRunTaskEvidence
      .mockResolvedValueOnce({ ...emptyPage, attempt_id: earlier.attempt_id, items: [earlier] })
      .mockResolvedValueOnce(first)
      .mockResolvedValueOnce({ ...emptyPage, items: first.items })
      .mockResolvedValueOnce(missing);
    const user = renderCachedWorkbench(unknown, [{ attempt_id: earlier.attempt_id }, { attempt_id: failed.attempt_id }]);
    const attempt = screen.getByLabelText('Attempt');
    await user.selectOptions(attempt, earlier.attempt_id);
    await screen.findByRole('button', { name: 'S1 Earlier FAILED' });
    await user.selectOptions(attempt, failed.attempt_id);
    await screen.findByText(/more available/);
    await user.click(button('Show failed'));
    await screen.findByText('1 of 1 loaded tasks');
    await user.click(button('All tasks'));
    await user.click(await screen.findByRole('button', { name: 'S1 FQC FAILED' }));
    await resolveAttempt(missing);
    await expectUnavailable();
    expect(screen.queryByLabelText('Task Inspector')).toBeNull();
    expect(screen.getByTestId('granted-task')).toBeEmptyDOMElement();
    await user.selectOptions(attempt, earlier.attempt_id);
    expect(button('S1 Earlier FAILED')).toBeVisible();
    expect(screen.queryByLabelText('Task Inspector')).toBeNull();
    await user.selectOptions(attempt, failed.attempt_id);
    await expectUnavailable();
    expect(api.getRunTaskEvidence).toHaveBeenCalledTimes(4);
    await user.click(button('Show failed'));
    await expectUnavailable();
    expect(api.getRunTaskEvidence).toHaveBeenCalledTimes(5);
    expect(api.getRunTaskEvidence).toHaveBeenLastCalledWith(run.run_id, {
      attempt_id: failed.attempt_id, execution: 'FAILED', cursor: undefined,
    });
  });

  describe('selected task on a new run revision', () => {
    const running = { ...run, state: 'running' as const, revision: 7, resume_eligible: false };
    beforeEach(() => {
      vi.useFakeTimers({ toFake: ['setInterval', 'clearInterval'] });
      api.getRunTaskEvidence.mockResolvedValueOnce({
        ...emptyPage, items: [{ ...failed, execution: 'RUNNING', exit_status: null }],
      });
    });
    afterEach(() => { vi.useRealTimers(); });

    async function poll(revision: number) {
      api.getRun.mockResolvedValue({ run: { ...running, revision } });
      await act(async () => { await vi.advanceTimersByTimeAsync(3_000); });
    }

    it('uses the refreshed row for the inspector after a single selection', async () => {
      const finish = delayEvidenceRead();
      const user = renderCachedWorkbench(running);
      await user.click(await screen.findByRole('button', { name: 'UNASSIGNED FQC RUNNING' }));
      expect(screen.getByLabelText('Task Inspector')).toHaveTextContent('Running');
      await poll(8);
      await screen.findByText('Loading tasks…');
      expect(screen.queryByLabelText('Task Inspector')).toBeNull();
      expect(screen.getByTestId('granted-task')).toBeEmptyDOMElement();
      await finish({ ...emptyPage, items: [{ ...failed, exit_status: 23, duration_seconds: 15 }] });
      await screen.findByRole('button', { name: 'UNASSIGNED FQC FAILED' });
      const inspector = within(screen.getByLabelText('Task Inspector'));
      expect(inspector.getByText('Failed')).toBeVisible();
      expect(inspector.getByText('23')).toBeVisible();
      expect(inspector.getByText('15s')).toBeVisible();
      expect(screen.getByTestId('granted-task')).toHaveTextContent(failed.task_key);
      expect(api.getRunTaskEvidence).toHaveBeenCalledTimes(2);
      expect(api.listRunLogs).not.toHaveBeenCalled();
    });

    it('forgets the task and open log when a valid page no longer includes it', async () => {
      api.getRunTaskEvidence.mockResolvedValueOnce(emptyPage).mockResolvedValueOnce({ ...emptyPage, items: [failed] });
      api.listRunLogs.mockResolvedValueOnce({ chunks: [{ cursor: '0', text: 'old log' }], next_cursor: null });
      const user = renderCachedWorkbench(running);
      await user.click(await screen.findByRole('button', { name: 'UNASSIGNED FQC RUNNING' }));
      await user.click(button('.command.err · Open Full Log'));
      await screen.findByText('old log');
      await poll(8);
      await screen.findByText(noMatch);
      expect(screen.queryByRole('dialog')).toBeNull();
      expect(screen.queryByLabelText('Task Inspector')).toBeNull();
      expect(screen.getByTestId('granted-task')).toBeEmptyDOMElement();
      await poll(9);
      await screen.findByRole('button', { name: 'UNASSIGNED FQC FAILED' });
      expect(screen.queryByLabelText('Task Inspector')).toBeNull();
      expect(screen.getByTestId('granted-task')).toBeEmptyDOMElement();
      expect(api.listRunLogs).toHaveBeenCalledTimes(1);
    });
  });

  it.each([
    { previous: 'a task', items: first.items },
    { previous: 'no matches', items: [] },
  ])('discards a cached FAILED result with $previous until a new read succeeds after trace loss', async ({ items }) => {
    const user = await visitFailedFilter(items);
    if (items.length) {
      await user.click(button('S1 FQC FAILED'));
      expect(screen.getByTestId('granted-task')).toHaveTextContent('first');
    }
    api.getRunTaskEvidence.mockResolvedValueOnce(missing);
    const finish = delayEvidenceRead();
    await user.click(button('All tasks'));
    await user.click(button('Load more evidence'));
    await expectUnavailable();
    await expectUnavailable();
    expect(api.getRunTaskEvidence).toHaveBeenCalledTimes(3);
    expect(screen.getByTestId('granted-task')).toBeEmptyDOMElement();
    await user.click(button('Show failed'));
    expect(screen.queryByRole('table')).toBeNull();
    expect(screen.queryByText(/loaded tasks/)).toBeNull();
    expect(screen.queryByText(noMatch)).toBeNull();
    expect(screen.queryByLabelText('Task Inspector')).toBeNull();
    expect(screen.getByText('Loading tasks…')).toBeVisible();
    expect(api.getRunTaskEvidence).toHaveBeenCalledTimes(4);
    expect(api.getRunTaskEvidence).toHaveBeenLastCalledWith(run.run_id, {
      attempt_id: failed.attempt_id, execution: 'FAILED', cursor: undefined,
    });
    await finish({ ...emptyPage, items: [failed] });
    const recovered = await screen.findByRole('button', { name: 'UNASSIGNED FQC FAILED' });
    expect(screen.queryByText('S1')).toBeNull();
    expect(screen.queryByLabelText('Task Inspector')).toBeNull();
    expect(screen.getByTestId('granted-task')).toBeEmptyDOMElement();
    expect(api.listRunLogs).not.toHaveBeenCalled();
    await user.click(recovered);
    expect(screen.getByTestId('granted-task')).toHaveTextContent(failed.task_key);
    expect(button('.command.err · Open Full Log')).toBeEnabled();
  });

  it('withdraws the selected task if an earlier filter reports trace loss after switching back', async () => {
    const user = await visitFailedFilter();
    const finish = delayEvidenceRead();
    await user.click(button('All tasks'));
    await user.click(button('Load more evidence'));
    await user.click(button('Show failed'));
    await user.click(button('S1 FQC FAILED'));
    expect(screen.getByText('TAG · S1')).toBeVisible();
    await finish(missing);
    await expectUnavailable();
    expect(screen.queryByLabelText('Task Inspector')).toBeNull();
    expect(screen.getByTestId('granted-task')).toBeEmptyDOMElement();
    expect(api.getRunTaskEvidence).toHaveBeenCalledTimes(3);
    expect(api.listRunLogs).not.toHaveBeenCalled();
  });

  it('ignores an in-flight status read started before the trace was lost', async () => {
    api.getRunTaskEvidence.mockResolvedValueOnce(first);
    const finishMore = delayEvidenceRead();
    const finishStatus = delayEvidenceRead();
    const user = renderCachedWorkbench();
    await user.click(await screen.findByRole('button', { name: 'Load more evidence' }));
    const status = screen.getByLabelText('Execution status');
    await user.selectOptions(status, 'RUNNING');
    expect(screen.getByText('Loading tasks…')).toBeVisible();
    await finishMore(missing);
    await expectUnavailable();
    await finishStatus(emptyPage);
    await user.click(button('All tasks'));
    await user.selectOptions(status, 'RUNNING');
    await expectUnavailable();
    expect(api.getRunTaskEvidence).toHaveBeenCalledTimes(3);
  });

  it.each(['success', 'network error'])('keeps the cached filter after a page read ends in %s', async outcome => {
    const user = await visitFailedFilter();
    if (outcome === 'success') api.getRunTaskEvidence.mockResolvedValueOnce({ ...emptyPage, items: [failed] });
    else api.getRunTaskEvidence.mockRejectedValue(new Error('Offline'));
    await user.click(button('All tasks'));
    await user.click(button('Load more evidence'));
    if (outcome === 'success') await screen.findByText('2 of 2 loaded tasks');
    else await screen.findByRole('alert');
    await user.click(button(outcome === 'success' ? 'Failed (2)' : 'Show failed'));
    expect(screen.getByText('1 of 1 loaded tasks')).toBeVisible();
    expect(screen.queryByRole('alert')).toBeNull();
    expect(api.getRunTaskEvidence).toHaveBeenCalledTimes(outcome === 'success' ? 3 : 4);
  });

  it.each(['trace loss', 'access denial'])('preserves the cached pages of another attempt on %s', async outcome => {
    api.getRunTaskEvidence.mockResolvedValueOnce(first);
    if (outcome === 'trace loss') api.getRunTaskEvidence.mockResolvedValueOnce({ ...missing, attempt_id: 'attempt-1' });
    else api.getRunTaskEvidence.mockRejectedValue(new ApiError(403, 'SCOPE_INSUFFICIENT', 'Access denied'));
    const user = renderCachedWorkbench();
    await screen.findByText(/more available/);
    await user.selectOptions(screen.getByLabelText('Attempt'), 'attempt-1');
    if (outcome === 'trace loss') await expectUnavailable();
    else expect(await screen.findByRole('alert')).toHaveTextContent(/don’t have access/);
    await user.selectOptions(screen.getByLabelText('Attempt'), failed.attempt_id);
    expect(button('S1 FQC FAILED')).toBeVisible();
    expect(button('Load more evidence')).toBeEnabled();
    expect(api.getRunTaskEvidence).toHaveBeenCalledTimes(2);
  });

  it('distinguishes an unavailable trace from a complete empty result for the same attempt', async () => {
    api.getRunTaskEvidence.mockResolvedValueOnce(missing).mockResolvedValueOnce(emptyPage);
    const user = userEvent.setup();
    renderWithProviders(<EvidenceWorkbench initialRun={run} />);
    await expectUnavailable();
    await user.click(button('Show failed'));
    expect(await screen.findByText(noMatch)).toBeVisible();
    expect(screen.queryByRole('alert')).toBeNull();
    expect(api.getRunTaskEvidence).toHaveBeenCalledTimes(2);
    expect(api.getRunTaskEvidence).toHaveBeenLastCalledWith(run.run_id, expect.objectContaining({
      attempt_id: failed.attempt_id, execution: 'FAILED',
    }));
  });

  it('limits a local miss to loaded tasks until the user requests the matching page', async () => {
    api.getRunTaskEvidence.mockResolvedValueOnce(first).mockResolvedValueOnce({ ...emptyPage, items: [failed] });
    const user = userEvent.setup();
    renderWithProviders(<EvidenceWorkbench initialRun={run} />);
    await screen.findByRole('button', { name: 'S1 FQC FAILED' });
    await user.click(button('Unassigned'));
    expect(screen.getByText('No matches in the tasks loaded so far.')).toBeVisible();
    expect(screen.getByText('0 of 1 loaded tasks · more available')).toBeVisible();
    expect(screen.queryByText(noMatch)).toBeNull();
    expect(screen.queryByRole('alert')).toBeNull();
    expect(api.getRunTaskEvidence).toHaveBeenCalledTimes(1);
    await user.click(button('Load more evidence'));
    expect(await screen.findByRole('button', { name: 'UNASSIGNED FQC FAILED' })).toBeVisible();
    expect(screen.getByText('1 of 2 loaded tasks')).toBeVisible();
    expect(screen.queryByText(/loaded so far/)).toBeNull();
    expect(api.getRunTaskEvidence).toHaveBeenLastCalledWith(run.run_id, expect.objectContaining({
      attempt_id: failed.attempt_id, cursor: first.next_cursor,
    }));
    await user.click(button('Explicit filtered'));
    expect(screen.getByText(noMatch)).toBeVisible();
    expect(api.getRunTaskEvidence).toHaveBeenCalledTimes(2);
  });

  it('withdraws earlier rows, the inspector and open logs if a later page reports a missing trace', async () => {
    let finish!: (page: TaskEvidenceResponse) => void;
    const nextPage = new Promise<TaskEvidenceResponse>(resolve => { finish = resolve; });
    api.getRunTaskEvidence.mockResolvedValueOnce(first).mockReturnValueOnce(nextPage).mockResolvedValueOnce({
      ...emptyPage, attempt_id: 'attempt-1', items: [{ ...failed, attempt_id: 'attempt-1', process: 'Earlier' }],
    });
    api.listRunLogs.mockResolvedValueOnce({ chunks: [{ cursor: '0', text: 'A2 log' }], next_cursor: null, complete: true });
    const user = userEvent.setup();
    renderWithProviders(<EvidenceWorkbench initialRun={run} />);
    await user.click(await screen.findByRole('button', { name: 'S1 FQC FAILED' }));
    await user.click(button('Load more evidence'));
    expect(button('Loading more…')).toBeDisabled();
    await user.click(button('.command.err · Open Full Log'));
    expect(await screen.findByText('A2 log')).toBeVisible();
    await act(async () => { finish(missing); });
    await expectUnavailable();
    expect(screen.queryByRole('dialog')).toBeNull();
    expect(screen.queryByLabelText('Task Inspector')).toBeNull();
    await user.selectOptions(screen.getByLabelText('Attempt'), 'attempt-1');
    expect(await screen.findByRole('button', { name: 'UNASSIGNED Earlier FAILED' })).toBeVisible();
    expect(screen.queryByRole('alert')).toBeNull();
    expect(screen.queryByLabelText('Task Inspector')).toBeNull();
    expect(screen.queryByText('FQC')).toBeNull();
    expect(api.getRunTaskEvidence).toHaveBeenCalledTimes(3);
    expect(screen.queryByText('A2 log')).toBeNull();
    expect(api.listRunLogs).toHaveBeenCalledTimes(1);
  });
});

describe('TaskEvidence two-click diagnosis', () => {
  beforeEach(() => { vi.clearAllMocks(); });

  it('keeps FAILED and UNASSIGNED orthogonal, clears Attempt state, and opens logs on second click', async () => {
    api.getRun.mockResolvedValue({ run });
    api.getRunTaskEvidence.mockImplementation((_runId: string, params: { attempt_id?: string }) => Promise.resolve({
      run_id: 'run-1', attempt_id: params.attempt_id, items: params.attempt_id === 'attempt-2' ? [failed] : [],
      next_cursor: null, complete: true, issues: [],
    }));
    api.listRunLogs.mockResolvedValue({ chunks: [{ cursor: '1', text: 'exit=137\n' }], next_cursor: null, complete: true });
    const user = userEvent.setup();
    renderWithProviders(<EvidenceWorkbench initialRun={run} />);
    const cell = await screen.findByRole('button', { name: 'UNASSIGNED FQC FAILED' });
    expect(screen.getByRole('button', { name: 'Unassigned' })).toHaveAttribute('aria-pressed', 'false');
    expect(screen.getByRole('button', { name: 'Explicit filtered' })).toHaveAttribute('aria-pressed', 'false');
    await user.click(cell);
    expect(screen.getByText('UNASSIGNED · null (not guessed)')).toBeInTheDocument();
    expect(screen.getByText('137')).toBeInTheDocument();
    await user.click(screen.getByRole('button', { name: '.command.err · Open Full Log' }));
    expect(await screen.findByLabelText('Full task log')).toHaveTextContent('exit=137');
    expect(api.listRunLogs).toHaveBeenCalledWith('run-1', expect.objectContaining({ limit: 200 }));
    await user.click(screen.getByRole('button', { name: 'Close log' }));
    await user.selectOptions(screen.getByLabelText('Attempt'), 'attempt-1');
    await waitFor(() => expect(screen.queryByText('UNASSIGNED · null (not guessed)')).not.toBeInTheDocument());
  });

  it('opens attempt-wide streams for a task without a log and isolates reused task keys across Attempts', async () => {
    api.getRun.mockResolvedValue({ run });
    api.getRunTaskEvidence.mockImplementation(async (_runId: string, { attempt_id }: { attempt_id: string }) => ({
      run_id: run.run_id, attempt_id, next_cursor: null, complete: true, issues: [],
      items: [{
        ...failed, attempt_id, task_key: '2', process: 'CHECK', sample_id: 'S001',
        sample_attribution: 'TAG', exit_status: 17, log_artifact_id: null,
      }],
    }));
    api.listRunLogs.mockReset()
      .mockResolvedValueOnce({ chunks: [{ cursor: '0', text: 'CHECK_E17\n' }], next_cursor: '10', complete: false })
      .mockResolvedValueOnce({ chunks: [], next_cursor: null, complete: true })
      .mockRejectedValueOnce(new Error('Missing engine log'))
      .mockResolvedValueOnce({ chunks: [{ cursor: '0', text: 'Earlier output\n' }], next_cursor: null, complete: true });

    const user = userEvent.setup();
    renderWithProviders(<EvidenceWorkbench initialRun={run} />);
    const openLogs = async () => {
      await user.click(await screen.findByRole('button', { name: 'S001 CHECK FAILED' }));
      await user.click(screen.getByRole('button', { name: 'Open Attempt Logs' }));
      return screen.getByLabelText('Attempt log');
    };

    const log = await openLogs();
    expect(screen.getByRole('dialog', { name: 'Attempt logs · attempt-2' })).toHaveTextContent('multiple tasks');
    expect(screen.queryByLabelText('Full task log')).not.toBeInTheDocument();
    expect(screen.queryByRole('button', { name: '.command.err' })).not.toBeInTheDocument();
    await waitFor(() => expect(log).toHaveTextContent('CHECK_E17'));
    expect(screen.getByRole('button', { name: 'Load next cursor' })).toBeEnabled();
    await user.click(screen.getByRole('button', { name: 'stderr' }));
    await waitFor(() => expect(log).toHaveTextContent('No log bytes returned.'));
    expect(log).not.toHaveTextContent('CHECK_E17');
    await user.click(screen.getByRole('button', { name: 'engine.log' }));
    expect(await screen.findByRole('alert')).toHaveTextContent('Log unavailable');
    expect(log).not.toHaveTextContent('No log bytes returned.');
    expect(screen.getByRole('button', { name: 'Copy log' })).toBeDisabled();
    await user.click(screen.getByRole('button', { name: 'Close log' }));

    await user.selectOptions(screen.getByLabelText('Attempt'), 'attempt-1');
    const earlier = await openLogs();
    await waitFor(() => expect(earlier).toHaveTextContent('Earlier output'));
    expect(earlier).not.toHaveTextContent('CHECK_E17');
    expect(screen.queryByRole('button', { name: 'Load next cursor' })).not.toBeInTheDocument();
    expect(api.listRunLogs.mock.calls.map(([id, params]) => [id, params.artifact_id, params.cursor])).toEqual([
      ['run-1', 'attempt-2.stdout', undefined], ['run-1', 'attempt-2.stderr', undefined],
      ['run-1', 'attempt-2.engine.log', undefined], ['run-1', 'attempt-1.stdout', undefined],
    ]);
  });

  it.each([
    ['PACK_VERSION_UNAVAILABLE', 'Restore the original workflow version.'],
    ['REFERENCE_UNAVAILABLE', "Restore this run's original reference binding."],
  ])('waits for a manual check and retry after %s', async (code, message) => {
    const created: RunRecord = { ...run, state: 'created', active_attempt_id: null, parent_attempt_id: null, resume_eligible: false };
    const planned = { ...created, state: 'planned', revision: 5 };
    api.getRun.mockResolvedValue({ run: created, attempts: [] });
    api.triggerPreflight.mockRejectedValueOnce(new ApiError(409, 'SNAPSHOT_STALE', 'SNAPSHOT_STALE', [
      { code: 'SNAPSHOT_STALE', message: 'SNAPSHOT_STALE' },
      { code, message },
    ]));
    const user = userEvent.setup();
    renderWithProviders(<EvidenceWorkbench initialRun={created} />);
    const check = () => screen.getByRole('button', { name: 'Check readiness' });
    expect(api.triggerPreflight).not.toHaveBeenCalled();
    await user.click(check());
    expect(await screen.findByText(`409 ${code} · ${message}`)).toBeVisible();
    expect(api.triggerPreflight).toHaveBeenCalledTimes(1);
    expect(screen.queryByRole('button', { name: 'Start run' })).toBeNull();
    api.triggerPreflight.mockResolvedValueOnce({ run: planned });
    api.getRun.mockResolvedValue({ run: planned, attempts: [] });
    await user.click(check());
    expect(await screen.findByRole('button', { name: 'Start run' })).toBeEnabled();
    expect(screen.queryByRole('alert')).toBeNull();
    expect(api.triggerPreflight).toHaveBeenCalledTimes(2);
    expect(api.startRun).not.toHaveBeenCalled();
  });

  it('shows the reason and directs a failed check with no attempts back to the draft', async () => {
    const created: RunRecord = { ...run, state: 'created', active_attempt_id: null, parent_attempt_id: null, resume_eligible: false };
    api.getRun.mockResolvedValueOnce({ run: created }).mockResolvedValue({
      run: { ...created, state: 'failed', revision: 5 }, attempts: [],
    });
    api.triggerPreflight.mockRejectedValueOnce(new ApiError(409, 'PLAN_FAILED', 'Site check failed.'));
    renderWithProviders(<EvidenceWorkbench initialRun={created} />);
    await userEvent.setup().click(screen.getByRole('button', { name: 'Check readiness' }));
    expect(await screen.findByRole('alert')).toHaveTextContent('Site check failed.');
    expect(screen.getByText(/prepare a new run from your draft/)).toBeVisible();
    expect(screen.queryByRole('button', { name: 'Check readiness' })).toBeNull();
    expect(screen.queryByRole('button', { name: 'Start run' })).toBeNull();
    expect(api.triggerPreflight).toHaveBeenCalledTimes(1);
    expect(api.getRunTaskEvidence).not.toHaveBeenCalled();
    expect(api.startRun).not.toHaveBeenCalled();
  });

  it('triggers preflight on created state and sends expected_run_revision on cancel', async () => {
    const createdRun: RunRecord = { ...run, state: 'created', revision: 4, active_attempt_id: null, parent_attempt_id: null, resume_eligible: false };
    api.getRun.mockResolvedValue({ run: createdRun });
    api.triggerPreflight.mockResolvedValue({ run: { ...createdRun, state: 'planned', revision: 5 } });
    api.cancelRun.mockResolvedValue({ run: { ...createdRun, state: 'cancelled', revision: 5 } });
    const user = userEvent.setup();
    renderWithProviders(<EvidenceWorkbench initialRun={createdRun} />);
    await user.click(await screen.findByRole('button', { name: 'Check readiness' }));
    expect(api.triggerPreflight).toHaveBeenCalledWith('run-1', { expected_run_revision: 4 });
    await user.click(screen.getByRole('button', { name: 'Cancel' }));
    await user.click(screen.getByRole('button', { name: 'Confirm cancellation' }));
    expect(api.cancelRun).toHaveBeenCalledWith('run-1', expect.objectContaining({ expected_run_revision: 4 }));
  });

  it('waits for manual start when a lost check response is followed by a confirmed plan', async () => {
    const created: RunRecord = { ...run, state: 'created', active_attempt_id: null, parent_attempt_id: null, resume_eligible: false };
    api.getRun.mockResolvedValueOnce({ run: created }).mockResolvedValue({
      run: { ...created, state: 'planned', revision: 5 }, attempts: [],
    });
    api.triggerPreflight.mockRejectedValueOnce(new Error('Connection lost'));
    renderWithProviders(<EvidenceWorkbench initialRun={created} />);
    await userEvent.setup().click(screen.getByRole('button', { name: 'Check readiness' }));
    expect(await screen.findByRole('button', { name: 'Start run' })).toBeEnabled();
    expect(screen.queryByRole('alert')).toBeNull();
    expect(api.triggerPreflight).toHaveBeenCalledTimes(1);
    expect(api.startRun).not.toHaveBeenCalled();
  });

  it('refreshes the run after a lost start response without submitting the job again', async () => {
    const planned: RunRecord = { ...run, state: 'planned', active_attempt_id: null, parent_attempt_id: null, resume_eligible: false };
    api.getRun.mockResolvedValueOnce({ run: planned }).mockResolvedValue({
      run: { ...planned, state: 'queued', revision: 4, active_attempt_id: 'attempt-1' },
    });
    api.getRunTaskEvidence.mockImplementation(emptyEvidence);
    api.startRun.mockRejectedValueOnce(new Error('Connection lost'));
    renderWithProviders(<EvidenceWorkbench initialRun={planned} />);
    await userEvent.setup().click(screen.getByRole('button', { name: 'Start run' }));
    expect(await screen.findByText('Run queued')).toBeVisible();
    expect(api.getRunTaskEvidence.mock.calls.map(([, params]) => params.attempt_id)).toEqual(['attempt-1']);
    expect(screen.queryByRole('alert')).toBeNull();
    expect(screen.queryByRole('button', { name: 'Start run' })).toBeNull();
    expect(api.startRun).toHaveBeenCalledTimes(1);
  });

  it.each([
    [new Error('Connection lost'), 'Check the run status before retrying.'],
    [new ApiError(409, 'SNAPSHOT_STALE', 'Restore the original workflow version.'), '409 SNAPSHOT_STALE · Restore the original workflow version.'],
  ])('keeps the start error visible while still planned (%s)', async (error, message) => {
    const planned: RunRecord = { ...run, state: 'planned', active_attempt_id: null, parent_attempt_id: null, resume_eligible: false };
    api.getRun.mockResolvedValue({ run: planned });
    api.startRun.mockRejectedValueOnce(error);
    renderWithProviders(<EvidenceWorkbench initialRun={planned} />);
    await userEvent.setup().click(screen.getByRole('button', { name: 'Start run' }));
    expect(await screen.findByRole('alert')).toHaveTextContent(message);
    expect(screen.getByRole('button', { name: 'Start run' })).toBeEnabled();
    expect(api.startRun).toHaveBeenCalledTimes(1);
  });

  it('paginates task evidence with next_cursor and forwards execution filter to the server', async () => {
    const page1Item: TaskEvidenceItem = {
      ...failed, task_key: 'task-1', sample_id: 'S1', sample_attribution: 'TAG', execution: 'SUCCEEDED', exit_status: 0, log_artifact_id: null,
    };
    const page2Item: TaskEvidenceItem = {
      ...failed, task_key: 'task-2', sample_id: 'S2', sample_attribution: 'TAG', execution: 'FAILED', exit_status: 137,
    };
    api.getRun.mockResolvedValue({ run });
    api.getRunTaskEvidence.mockImplementation((_runId: string, params: { cursor?: string; execution?: string }) => {
      if (params.execution === 'FAILED') {
        return Promise.resolve({ run_id: 'run-1', attempt_id: 'attempt-2', items: [page2Item], next_cursor: null, complete: true, issues: [] });
      }
      if (params.cursor === '100') {
        return Promise.resolve({ run_id: 'run-1', attempt_id: 'attempt-2', items: [page2Item], next_cursor: null, complete: true, issues: [] });
      }
      return Promise.resolve({ run_id: 'run-1', attempt_id: 'attempt-2', items: [page1Item], next_cursor: '100', complete: false, issues: [] });
    });
    const user = userEvent.setup();
    renderWithProviders(<EvidenceWorkbench initialRun={run} />);
    expect(await screen.findByRole('button', { name: 'S1 FQC SUCCEEDED' })).toBeInTheDocument();
    await user.click(screen.getByRole('button', { name: 'Load more evidence' }));
    expect(await screen.findByRole('button', { name: 'S2 FQC FAILED' })).toBeInTheDocument();
    await user.click(screen.getByRole('button', { name: 'Failed (1)' }));
    await waitFor(() => expect(api.getRunTaskEvidence).toHaveBeenCalledWith('run-1', expect.objectContaining({ execution: 'FAILED' })));
    expect(await screen.findByRole('button', { name: 'S2 FQC FAILED' })).toBeInTheDocument();
  });

  it('populates Attempt dropdown and loads evidence from last_attempt_id after a first succeeded Attempt', async () => {
    const succeededFirstRun = {
      ...run,
      state: 'succeeded' as const,
      active_attempt_id: null,
      parent_attempt_id: null,
      last_attempt_id: 'attempt-first-ok',
      current_generation_id: 'g-attempt-first-ok',
      resume_eligible: false,
      resume_reasons: ['RUN_NOT_RETRYABLE'],
    } as RunRecord;
    const succeededItem: TaskEvidenceItem = {
      ...failed,
      task_key: 'attempt-first-ok',
      attempt_id: 'attempt-first-ok',
      process: 'custom',
      execution: 'SUCCEEDED',
      exit_status: 0,
      log_artifact_id: 'attempt-first-ok.stdout',
    };
    api.getRun.mockResolvedValue({ run: succeededFirstRun });
    api.getRunTaskEvidence.mockResolvedValue({
      run_id: 'run-1',
      attempt_id: 'attempt-first-ok',
      items: [succeededItem],
      next_cursor: null,
      complete: true,
      issues: [],
    });

    renderWithProviders(<EvidenceWorkbench initialRun={succeededFirstRun} />);
    const select = await screen.findByLabelText('Attempt') as HTMLSelectElement;
    expect(select.value).toBe('attempt-first-ok');
    expect(Array.from(select.options).map((opt) => opt.value)).toContain('attempt-first-ok');
    expect(await screen.findByRole('button', { name: 'UNASSIGNED custom SUCCEEDED' })).toBeInTheDocument();
  });
});

describe('Task evidence waiting state and failed filter semantics', () => {
  const activeRun: RunRecord = {
    ...run, state: 'queued', revision: 4, active_attempt_id: 'attempt-2',
    parent_attempt_id: 'attempt-1', resume_eligible: false,
  };
  const missingTrace = (attempt_id: string): TaskEvidenceResponse => ({
    run_id: activeRun.run_id, attempt_id, items: [], next_cursor: null, complete: false,
    issues: [{ code: 'TRACE_UNAVAILABLE', severity: 'error', message: 'Missing trace' }],
  });
  const succeededItem = (index: number): TaskEvidenceItem => ({
    ...failed, task_key: `task-${index}`, sample_id: `S${index}`, sample_attribution: 'TAG',
    execution: 'SUCCEEDED', exit_status: 0, log_artifact_id: null,
  });

  beforeEach(() => {
    vi.clearAllMocks();
    api.getRun.mockReset();
    api.getRunTaskEvidence.mockReset();
  });

  afterEach(() => {
    vi.useRealTimers();
  });

  it.each(['queued', 'running'] as const)(
    'shows a neutral waiting notice and Show failed without a red cross while %s active attempt has no trace yet, then updates on poll',
    async (state) => {
      vi.useFakeTimers({ toFake: ['setInterval', 'clearInterval'] });
      const current = { ...activeRun, state };
      const completed = {
        ...current, state: 'succeeded' as const, revision: 5,
        active_attempt_id: null, last_attempt_id: 'attempt-2', current_generation_id: 'gen-2',
      };
      const items = Array.from({ length: 9 }, (_, i) => succeededItem(i + 1));
      api.getRun.mockResolvedValue({ run: current });
      api.getRunTaskEvidence.mockResolvedValueOnce(missingTrace('attempt-2')).mockResolvedValueOnce({
        run_id: current.run_id, attempt_id: 'attempt-2', items, next_cursor: null, complete: true, issues: [],
      });

      renderWithProviders(<EvidenceWorkbench initialRun={current} />);
      const waiting = await screen.findByText(/Waiting for task report/);
      expect(waiting).toHaveAttribute('role', 'status');
      expect(waiting).toHaveClass('notice');
      expect(waiting).not.toHaveClass('notice-error');
      expect(screen.queryByRole('alert')).toBeNull();

      const failedButton = screen.getByRole('button', { name: 'Show failed' });
      expect(failedButton).toHaveAttribute('aria-pressed', 'false');
      expect(failedButton.querySelector('svg')).toBeNull();
      expect(screen.queryByText(/Failed \(0\)/)).toBeNull();
      expect(api.getRunTaskEvidence).toHaveBeenCalledTimes(1);

      api.getRun.mockResolvedValue({ run: completed });
      await act(async () => { await vi.advanceTimersByTimeAsync(3_000); });
      expect(await screen.findByText('Results published')).toBeVisible();
      expect(await screen.findByRole('button', { name: 'S1 FQC SUCCEEDED' })).toBeVisible();
      expect(screen.queryByText(/Waiting for task report/)).toBeNull();
      const zeroFailed = screen.getByRole('button', { name: 'Failed (0)' });
      expect(zeroFailed.querySelector('svg')).toBeNull();
      expect(zeroFailed).not.toHaveClass('text-status-failed');
      expect(api.getRunTaskEvidence).toHaveBeenCalledTimes(2);
    },
  );

  it('distinguishes failed counts from incomplete pages, filtered subsets, and real failures without extra requests', async () => {
    const completed = {
      ...activeRun, state: 'failed' as const, revision: 6, active_attempt_id: null, last_attempt_id: 'attempt-2',
    } as RunRecord;
    const page1 = [succeededItem(1), succeededItem(2)];
    api.getRun.mockResolvedValue({ run: completed });
    api.getRunTaskEvidence
      .mockResolvedValueOnce({
        run_id: completed.run_id, attempt_id: 'attempt-2', items: page1, next_cursor: '2', complete: false, issues: [],
      })
      .mockResolvedValueOnce({
        run_id: completed.run_id, attempt_id: 'attempt-2', items: [failed], next_cursor: null, complete: true, issues: [],
      })
      .mockResolvedValueOnce({
        run_id: completed.run_id, attempt_id: 'attempt-2', items: page1, next_cursor: null, complete: true, issues: [],
      })
      .mockResolvedValueOnce({
        run_id: completed.run_id, attempt_id: 'attempt-2', items: [failed], next_cursor: '1', complete: false, issues: [],
      });

    const user = userEvent.setup();
    renderWithProviders(<EvidenceWorkbench initialRun={completed} />);
    await screen.findByRole('button', { name: 'S1 FQC SUCCEEDED' });
    // Incomplete pagination never guesses Failed (0) or uses the current page size.
    expect(screen.getByRole('button', { name: 'Show failed' }).querySelector('svg')).toBeNull();
    expect(api.getRunTaskEvidence).toHaveBeenCalledTimes(1);

    await user.click(screen.getByRole('button', { name: 'Load more evidence' }));
    const oneFailed = await screen.findByRole('button', { name: 'Failed (1)' });
    expect(oneFailed.querySelector('svg')).not.toBeNull();
    expect(screen.getByText('Run failed')).toBeVisible();

    // Selecting another execution status only loads a subset, so failed count stays unknown.
    await user.selectOptions(screen.getByLabelText('Execution status'), 'SUCCEEDED');
    await screen.findByText('2 of 2 loaded tasks');
    expect(screen.getByRole('button', { name: 'Show failed' }).querySelector('svg')).toBeNull();
    expect(screen.queryByText('Failed (0)')).toBeNull();

    // Filtered FAILED subset keeps Show failed without a red cross even when complete=true.
    await user.click(screen.getByRole('button', { name: 'Show failed' }));
    await screen.findByText(/1 of 1 loaded tasks · more available/);
    expect(screen.getByRole('button', { name: 'Show failed' }).querySelector('svg')).toBeNull();
    expect(screen.queryByText('Failed (1)')).toBeNull();
  });

  it.each([
    { label: '0 failed items', items: [] },
    { label: '1 failed item', items: [failed] },
  ])('keeps Show failed without a red cross when clicking from an incomplete All tasks list to a complete FAILED subset ($label)', async ({ items }) => {
    const completed = {
      ...activeRun, state: 'failed' as const, revision: 6, active_attempt_id: null, last_attempt_id: 'attempt-2',
    } as RunRecord;
    api.getRun.mockResolvedValue({ run: completed });
    api.getRunTaskEvidence
      .mockResolvedValueOnce({
        run_id: completed.run_id, attempt_id: 'attempt-2', items: [succeededItem(1)], next_cursor: '1', complete: false, issues: [],
      })
      .mockResolvedValueOnce({
        run_id: completed.run_id, attempt_id: 'attempt-2', items, next_cursor: null, complete: true, issues: [],
      });

    const user = userEvent.setup();
    renderWithProviders(<EvidenceWorkbench initialRun={completed} />);
    const showFailed = await screen.findByRole('button', { name: 'Show failed' });
    expect(showFailed.querySelector('svg')).toBeNull();
    await user.click(showFailed);
    await screen.findByText(items.length ? '1 of 1 loaded tasks' : 'No evidence matches these filters.');
    const activeShowFailed = screen.getByRole('button', { name: 'Show failed' });
    expect(activeShowFailed).toHaveAttribute('aria-pressed', 'true');
    expect(activeShowFailed.querySelector('svg')).toBeNull();
    expect(screen.queryByText(/Failed \(/)).toBeNull();
    expect(api.getRunTaskEvidence).toHaveBeenCalledTimes(2);
  });

  it('keeps Show failed without Failed (0) when a cancelled run has no attempt yet', async () => {
    const cancelledNoAttempt = {
      ...activeRun, state: 'cancelled' as const, active_attempt_id: null, parent_attempt_id: null,
    } as RunRecord;
    api.getRun.mockResolvedValue({ run: cancelledNoAttempt, attempts: [] });
    api.getRunTaskEvidence.mockResolvedValueOnce({
      run_id: cancelledNoAttempt.run_id, attempt_id: '', items: [], next_cursor: null, complete: true, issues: [],
    });

    renderWithProviders(<EvidenceWorkbench initialRun={cancelledNoAttempt} />);
    expect(await screen.findByText('No evidence matches these filters.')).toBeVisible();
    expect(screen.getByLabelText('Attempt')).toHaveValue('');
    const showFailed = screen.getByRole('button', { name: 'Show failed' });
    expect(showFailed.querySelector('svg')).toBeNull();
    expect(screen.queryByText('Failed (0)')).toBeNull();
  });

  it('never masks historical attempts, finished runs, access denials, gone attempts, or request errors as waiting', async () => {
    const running: RunRecord = { ...activeRun, state: 'running' };
    api.getRun.mockResolvedValue({ run: running, attempts: [{ attempt_id: 'attempt-1' }, { attempt_id: 'attempt-2' }] });
    api.getRunTaskEvidence
      .mockResolvedValueOnce(missingTrace('attempt-2'))
      .mockResolvedValueOnce(missingTrace('attempt-1'))
      .mockRejectedValueOnce(new ApiError(403, 'SCOPE_INSUFFICIENT', 'Access denied'))
      .mockRejectedValueOnce(new ApiError(404, 'NOT_FOUND', 'Missing attempt'))
      .mockRejectedValueOnce(new ApiError(500, 'INTERNAL', 'Server error'));

    const user = userEvent.setup();
    renderWithProviders(<EvidenceWorkbench initialRun={running} />);
    expect(await screen.findByText(/Waiting for task report/)).toBeVisible();

    // Historical attempt while active attempt is running must show unavailable alert.
    await user.selectOptions(screen.getByLabelText('Attempt'), 'attempt-1');
    expect(await screen.findByRole('alert')).toHaveTextContent('Task evidence unavailable for this attempt.');
    expect(screen.queryByText(/Waiting for task report/)).toBeNull();

    // Access denial (403) on active attempt after switching back.
    await user.selectOptions(screen.getByLabelText('Attempt'), 'attempt-2');
    expect(await screen.findByRole('alert')).toHaveTextContent(/don’t have access/);
    expect(screen.queryByText(/Waiting for task report/)).toBeNull();

    // Gone attempt (404) when switching filter.
    await user.click(screen.getByRole('button', { name: 'Show failed' }));
    expect(await screen.findByRole('alert')).toHaveTextContent(/attempt is no longer available/);

    // Request error (500) on status filter.
    await user.selectOptions(screen.getByLabelText('Execution status'), 'RUNNING');
    expect(await screen.findByRole('alert')).toHaveTextContent('Task evidence unavailable for this attempt.');
    expect(screen.queryByText(/Waiting for task report/)).toBeNull();
  });

  it.each(['verifying', 'succeeded', 'failed', 'cancelled', 'retryable', 'verification_failed'] as const)(
    'shows Task evidence unavailable alert instead of waiting when %s run lacks trace',
    async (state) => {
      const target: RunRecord = {
        ...activeRun, state,
        active_attempt_id: state === 'verifying' ? 'attempt-2' : null,
        last_attempt_id: 'attempt-2',
        parent_attempt_id: state === 'retryable' ? 'attempt-2' : 'attempt-1',
      } as RunRecord;
      api.getRun.mockResolvedValue({ run: target });
      api.getRunTaskEvidence.mockResolvedValueOnce(missingTrace('attempt-2'));

      renderWithProviders(<EvidenceWorkbench initialRun={target} />);
      if (state === 'verifying') {
        expect(screen.getByText('Verifying results')).toBeVisible();
      }
      expect(await screen.findByRole('alert')).toHaveTextContent('Task evidence unavailable for this attempt.');
      expect(screen.queryByText(/Waiting for task report/)).toBeNull();
      expect(screen.getByRole('button', { name: 'Show failed' }).querySelector('svg')).toBeNull();
    },
  );
});
