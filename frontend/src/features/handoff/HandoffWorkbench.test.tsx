import { screen, waitFor } from '@testing-library/react';
import userEvent from '@testing-library/user-event';
import { describe, expect, it, vi } from 'vitest';
import { ApiError } from '../../api/fetcher';
import type { RunRecord } from '../../api/generated/models';
import { renderWithProviders } from '../../test/test-utils';
import { HandoffWorkbench } from './HandoffWorkbench';

const runs = vi.hoisted(() => ({
  listRunGenerations: vi.fn(), getRunGenerationHandoff: vi.fn(), listRunArtifacts: vi.fn(), listRunQcMetrics: vi.fn(), downloadRunArtifact: vi.fn(),
}));
const viewer = vi.hoisted(() => ({ getRunBrowserSession: vi.fn(), readRunBrowserTrackBytes: vi.fn() }));
vi.mock('../../api/generated/runs/runs', () => runs);
vi.mock('../../api/generated/viewer/viewer', () => viewer);

const run: RunRecord = {
  run_id: 'run-1', workflow_id: 'pack-1', revision: 1, state: 'succeeded', active_attempt_id: 'attempt-1',
  resume_eligible: false, resume_reasons: [], isolation_level: 'cgroup_v2', cleanup_scope: 'process_tree',
  created_at: '2026-01-01T00:00:00Z', updated_at: '2026-01-01T00:00:00Z',
};
const generations = [
  { generation_id: 'gen-current', attempt_id: 'attempt-1', manifest_sha256: 'a'.repeat(64), current: true, state: 'published', retention_policy: 'standard' },
  { generation_id: 'gen-old', attempt_id: 'attempt-0', manifest_sha256: 'b'.repeat(64), current: false, state: 'reclaimed', retention_policy: 'ephemeral' },
];

describe('Generation pin and 410 tombstone', () => {
  it('preserves a reclaimed historical generation without falling back to CURRENT', async () => {
    runs.listRunGenerations.mockResolvedValue({ run_id: 'run-1', current_generation_id: 'gen-current', generations });
    runs.getRunGenerationHandoff.mockImplementation((_run: string, generation: string) => generation === 'gen-old'
      ? Promise.reject(new ApiError(410, 'GENERATION_RECLAIMED', 'Generation reclaimed.'))
      : Promise.resolve({ run_id: 'run-1', attempt_id: 'attempt-1', generation_id: generation, manifest_sha256: 'a'.repeat(64), bundle_json: '{}\n', bundle_json_sha256: '0'.repeat(64), consumers: [], issues: [] }));
    runs.listRunArtifacts.mockImplementation((_run: string, params: { generation_id: string }) => Promise.resolve({ generation_id: params.generation_id, artifacts: [], next_cursor: null }));
    runs.listRunQcMetrics.mockImplementation((_run: string, params: { generation_id: string }) => Promise.resolve({ generation_id: params.generation_id, metrics: [], matrix_columns: [], ready_handoff: true }));
    viewer.getRunBrowserSession.mockImplementation((_run: string, params: { generation_id: string }) => Promise.resolve({ run_id: 'run-1', generation_id: params.generation_id, session_id: 'session', tracks: [] }));
    const user = userEvent.setup();
    renderWithProviders(<HandoffWorkbench run={run} />);
    await screen.findByLabelText('Generation pin · never auto-fallback');
    await user.selectOptions(screen.getByLabelText('Generation pin · never auto-fallback'), 'gen-old');
    expect(await screen.findByText('Tombstone for gen-old')).toBeInTheDocument();
    expect(screen.getByText('410 GONE — Generation Reclaimed')).toBeInTheDocument();
    const currentCalls = runs.getRunGenerationHandoff.mock.calls.filter((call) => call[1] === 'gen-current').length;
    await waitFor(() => expect(runs.getRunGenerationHandoff).toHaveBeenCalledWith('run-1', 'gen-old', expect.anything()));
    expect(runs.getRunGenerationHandoff.mock.calls.filter((call) => call[1] === 'gen-current')).toHaveLength(currentCalls);
  });
});
