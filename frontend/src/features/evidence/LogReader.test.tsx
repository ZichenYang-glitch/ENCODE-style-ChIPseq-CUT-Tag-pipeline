import { QueryClient, QueryClientProvider } from '@tanstack/react-query';
import { render, screen, waitFor } from '@testing-library/react';
import userEvent from '@testing-library/user-event';
import { MemoryRouter } from 'react-router-dom';
import { beforeEach, describe, expect, it, vi } from 'vitest';
import type { RunRecord, TaskEvidenceItem } from '../../api/generated/models';
import { AgentProvider } from '../../app/agent-context';
import { EvidenceWorkbench } from './EvidenceWorkbench';
import { buildLogArtifactId, LogReader } from './LogReader';

const api = vi.hoisted(() => ({
  getRun: vi.fn(),
  getRunTaskEvidence: vi.fn(),
  startRun: vi.fn(),
  cancelRun: vi.fn(),
  triggerPreflight: vi.fn(),
  listRunLogs: vi.fn(),
}));
vi.mock('../../api/generated/runs/runs', () => api);

function renderWithStaleCache(ui: React.ReactElement) {
  const client = new QueryClient({
    defaultOptions: { queries: { retry: false, staleTime: 30_000 } },
  });
  return render(
    <QueryClientProvider client={client}>
      <AgentProvider>{ui}</AgentProvider>
    </QueryClientProvider>,
  );
}

describe('LogReader stream/attempt isolation and cache stability', () => {
  beforeEach(() => {
    vi.clearAllMocks();
  });

  it('builds attempt-qualified artifact_id values for all streams', () => {
    expect(buildLogArtifactId('ATTEMPT_1', '.command.err', 'ATTEMPT_1.stdout')).toBe('ATTEMPT_1.stderr');
    expect(buildLogArtifactId('ATTEMPT_1', 'stdout', 'ATTEMPT_1.stdout')).toBe('ATTEMPT_1.stdout');
    expect(buildLogArtifactId('ATTEMPT_1', 'engine.log', 'ATTEMPT_1.stdout')).toBe('ATTEMPT_1.engine.log');
  });

  it('never requests the latest attempt when the selected ID cannot qualify a stream', async () => {
    const user = userEvent.setup();
    renderWithStaleCache(
      <LogReader runId="run-1" attemptId="old.1" taskKey="2" artifactId={null} onClose={vi.fn()} />,
    );
    expect(screen.getByRole('alert')).toHaveTextContent('Log unavailable');
    await user.click(screen.getByRole('button', { name: 'stderr' }));
    expect(api.listRunLogs).not.toHaveBeenCalled();
  });

  it('routes .command.err to stderr, preserves stdout across repeated click & cache-hit switches, and isolates pagination', async () => {
    api.listRunLogs.mockImplementation(async (_runId: string, params: { artifact_id?: string; stream_name?: string; cursor?: string }) => {
      if (params.artifact_id === 'ATTEMPT_1.stderr') {
        return { chunks: [], next_cursor: null, complete: true };
      }
      if (params.artifact_id === 'ATTEMPT_1.stdout') {
        if (params.cursor === '10') {
          return { chunks: [{ cursor: '10', text: '20\n' }], next_cursor: null, complete: true };
        }
        return { chunks: [{ cursor: '0', text: 'fragments\n' }], next_cursor: '10', complete: false };
      }
      if (params.artifact_id === 'ATTEMPT_1.engine.log') {
        return { chunks: [{ cursor: '0', text: 'engine boot ok\n' }], next_cursor: null, complete: true };
      }
      throw new Error(`Unexpected log request: ${JSON.stringify(params)}`);
    });

    const user = userEvent.setup();
    renderWithStaleCache(
      <LogReader
        runId="run-1"
        attemptId="ATTEMPT_1"
        taskKey="ATTEMPT_1"
        artifactId="ATTEMPT_1.stdout"
        onClose={vi.fn()}
      />,
    );

    // Opening .command.err must request ATTEMPT_1.stderr (NOT ATTEMPT_1.stdout) and render empty stderr.
    await waitFor(() => expect(api.listRunLogs).toHaveBeenCalledWith('run-1', expect.objectContaining({
      artifact_id: 'ATTEMPT_1.stderr',
      stream_name: '.command.err',
      cursor: undefined,
      limit: 200,
    })));
    expect(await screen.findByLabelText('Full task log')).toHaveTextContent('No log bytes returned.');

    // Switch to stdout and paginate.
    await user.click(screen.getByRole('button', { name: 'stdout' }));
    expect(await screen.findByLabelText('Full task log')).toHaveTextContent('fragments');
    await user.click(screen.getByRole('button', { name: 'Load next cursor' }));
    await waitFor(() => {
      const log = screen.getByLabelText('Full task log');
      expect(log).toHaveTextContent('fragments');
      expect(log).toHaveTextContent('20');
    });
    const callsAfterPagination = api.listRunLogs.mock.calls.length;

    // Repeated click on already-selected stdout must keep content visible without clearing or refetching.
    await user.click(screen.getByRole('button', { name: 'stdout' }));
    expect(screen.getByLabelText('Full task log')).toHaveTextContent('fragments');
    expect(screen.getByLabelText('Full task log')).toHaveTextContent('20');
    expect(api.listRunLogs.mock.calls.length).toBe(callsAfterPagination);

    // Switch to .command.err (cache hit) -> empty stderr, zero bleed from stdout.
    await user.click(screen.getByRole('button', { name: '.command.err' }));
    expect(await screen.findByLabelText('Full task log')).toHaveTextContent('No log bytes returned.');
    expect(api.listRunLogs.mock.calls.length).toBe(callsAfterPagination);

    // Switch back to stdout within staleTime (cache hit, NO new request) -> both pages remain intact!
    await user.click(screen.getByRole('button', { name: 'stdout' }));
    expect(await screen.findByLabelText('Full task log')).toHaveTextContent('fragments');
    expect(screen.getByLabelText('Full task log')).toHaveTextContent('20');
    expect(api.listRunLogs.mock.calls.length).toBe(callsAfterPagination);

    // Switch to engine.log -> sends ATTEMPT_1.engine.log.
    await user.click(screen.getByRole('button', { name: 'engine.log' }));
    expect(await screen.findByLabelText('Full task log')).toHaveTextContent('engine boot ok');
    expect(api.listRunLogs).toHaveBeenLastCalledWith('run-1', expect.objectContaining({
      artifact_id: 'ATTEMPT_1.engine.log',
      stream_name: 'engine.log',
    }));
  });

  it('isolates stdout, stderr, engine.log, and pagination across two Attempts in EvidenceWorkbench', async () => {
    const run: RunRecord = {
      run_id: 'run-2',
      workflow_id: 'sample-count',
      revision: 5,
      state: 'succeeded',
      active_attempt_id: null,
      parent_attempt_id: 'ATTEMPT_OLD',
      resume_eligible: false,
      resume_reasons: [],
      cache_envelope_sha256: null,
      isolation_level: 'process',
      cleanup_scope: 'process_tree',
      created_at: '2026-12-11T00:00:00Z',
      updated_at: '2026-12-11T00:00:00Z',
    };
    const runResponse = {
      run: { ...run, last_attempt_id: 'ATTEMPT_NEW' },
      attempts: [{ attempt_id: 'ATTEMPT_NEW' }, { attempt_id: 'ATTEMPT_OLD' }],
    };
    const makeTask = (attemptId: string): TaskEvidenceItem => ({
      task_key: attemptId,
      attempt_id: attemptId,
      process: 'custom',
      execution: 'SUCCEEDED',
      sample_id: null,
      sample_attribution: 'UNASSIGNED',
      task_hash: '',
      native_id: null,
      exit_status: 0,
      started_at: null,
      completed_at: null,
      duration_seconds: null,
      log_artifact_id: `${attemptId}.stdout`,
      filtered_upstream: false,
    });

    api.getRun.mockResolvedValue(runResponse);
    api.getRunTaskEvidence.mockImplementation(async (_runId: string, params: { attempt_id?: string }) => {
      const target = params.attempt_id || 'ATTEMPT_NEW';
      return { run_id: 'run-2', attempt_id: target, items: [makeTask(target)], next_cursor: null, complete: true, issues: [] };
    });
    api.listRunLogs.mockImplementation(async (_runId: string, params: { artifact_id?: string }) => {
      const map: Record<string, { chunks: { cursor: string; text: string }[]; next_cursor: string | null; complete: boolean }> = {
        'ATTEMPT_NEW.stderr': { chunks: [], next_cursor: null, complete: true },
        'ATTEMPT_NEW.stdout': { chunks: [{ cursor: '0', text: 'new-attempt-stdout-99\n' }], next_cursor: null, complete: true },
        'ATTEMPT_NEW.engine.log': { chunks: [{ cursor: '0', text: 'new-attempt-engine\n' }], next_cursor: null, complete: true },
        'ATTEMPT_OLD.stderr': { chunks: [{ cursor: '0', text: 'old-attempt-stderr\n' }], next_cursor: null, complete: true },
        'ATTEMPT_OLD.stdout': { chunks: [{ cursor: '0', text: 'old-attempt-stdout-12\n' }], next_cursor: null, complete: true },
        'ATTEMPT_OLD.engine.log': { chunks: [{ cursor: '0', text: 'old-attempt-engine\n' }], next_cursor: null, complete: true },
      };
      const hit = params.artifact_id ? map[params.artifact_id] : undefined;
      if (!hit) throw new Error(`Missing attempt-scoped artifact_id: ${JSON.stringify(params)}`);
      return hit;
    });

    const user = userEvent.setup();
    renderWithStaleCache(<MemoryRouter><EvidenceWorkbench initialRun={runResponse.run as RunRecord} /></MemoryRouter>);

    // Default Attempt is ATTEMPT_NEW (last_attempt_id).
    await user.click(await screen.findByRole('button', { name: 'UNASSIGNED custom SUCCEEDED' }));
    await user.click(screen.getByRole('button', { name: '.command.err · Open Full Log' }));
    expect(await screen.findByLabelText('Full task log')).toHaveTextContent('No log bytes returned.');
    await user.click(screen.getByRole('button', { name: 'stdout' }));
    expect(await screen.findByLabelText('Full task log')).toHaveTextContent('new-attempt-stdout-99');
    await user.click(screen.getByRole('button', { name: 'engine.log' }));
    expect(await screen.findByLabelText('Full task log')).toHaveTextContent('new-attempt-engine');
    await user.click(screen.getByRole('button', { name: 'Close log' }));

    // Switch to historical Attempt ATTEMPT_OLD.
    await user.selectOptions(screen.getByLabelText('Attempt'), 'ATTEMPT_OLD');
    await user.click(await screen.findByRole('button', { name: 'UNASSIGNED custom SUCCEEDED' }));
    await user.click(screen.getByRole('button', { name: '.command.err · Open Full Log' }));
    expect(await screen.findByLabelText('Full task log')).toHaveTextContent('old-attempt-stderr');
    await user.click(screen.getByRole('button', { name: 'stdout' }));
    expect(await screen.findByLabelText('Full task log')).toHaveTextContent('old-attempt-stdout-12');
    expect(screen.getByLabelText('Full task log')).not.toHaveTextContent('new-attempt-stdout-99');
    await user.click(screen.getByRole('button', { name: 'engine.log' }));
    expect(await screen.findByLabelText('Full task log')).toHaveTextContent('old-attempt-engine');
    expect(screen.getByLabelText('Full task log')).not.toHaveTextContent('new-attempt-engine');
  });
});
