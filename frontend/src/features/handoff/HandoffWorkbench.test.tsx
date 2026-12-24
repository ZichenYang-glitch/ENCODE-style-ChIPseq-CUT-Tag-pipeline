import { createHash } from 'node:crypto';
import { useQuery } from '@tanstack/react-query';
import { act, screen, waitFor, within } from '@testing-library/react';
import userEvent from '@testing-library/user-event';
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { fetchSessionState } from '../../api/authClient';
import { ApiError } from '../../api/fetcher';
import type { RunArtifact, RunRecord } from '../../api/generated/models';
import { AuthProvider, useAuth } from '../../app/auth';
import { renderWithProviders } from '../../test/test-utils';
import { HandoffWorkbench } from './HandoffWorkbench';
import * as artifactDownload from '../../domain/handoff/artifactDownload';
import * as resultZip from '../../domain/handoff/resultZip';
import * as qualityReport from '../../domain/handoff/qualityReport';
import * as canonicalVerify from '../../domain/handoff/canonicalVerify';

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
  { generation_id: 'gen-current', attempt_id: 'attempt-1', manifest_sha256: 'a'.repeat(64), current: true, state: 'retained' as const, retention_policy: 'standard' as const },
  { generation_id: 'gen-old', attempt_id: 'attempt-0', manifest_sha256: 'b'.repeat(64), current: false, state: 'deleted' as const, retention_policy: 'ephemeral' as const },
];
const commandLabel = 'Offline verification command';
const currentCommand = `helixweave bundle verify . --manifest-sha256 ${'a'.repeat(64)} --json`;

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
    await screen.findByLabelText('Result version');
    await user.selectOptions(screen.getByLabelText('Result version'), 'gen-old');
    expect(await screen.findByText('Tombstone for gen-old')).toBeInTheDocument();
    expect(screen.getByText('410 GONE — Generation Reclaimed')).toBeInTheDocument();
    const currentCalls = runs.getRunGenerationHandoff.mock.calls.filter((call) => call[1] === 'gen-current').length;
    await waitFor(() => expect(runs.getRunGenerationHandoff).toHaveBeenCalledWith('run-1', 'gen-old', undefined, expect.anything()));
    expect(runs.getRunGenerationHandoff.mock.calls.filter((call) => call[1] === 'gen-current')).toHaveLength(currentCalls);
  });

  it('keeps focus in confirmation input across keystrokes and submits S2 DELETE envelope', async () => {
    runs.listRunGenerations.mockResolvedValue({ run_id: 'run-1', current_generation_id: 'gen-current', generations });
    runs.getRunGenerationHandoff.mockResolvedValue({ run_id: 'run-1', attempt_id: 'attempt-1', generation_id: 'gen-current', manifest_sha256: 'a'.repeat(64), bundle_json: '{}\n', bundle_json_sha256: '0'.repeat(64), consumers: [], issues: [] });
    runs.listRunArtifacts.mockResolvedValue({ generation_id: 'gen-current', artifacts: [], next_cursor: null });
    runs.listRunQcMetrics.mockResolvedValue({ generation_id: 'gen-current', metrics: [], matrix_columns: [], ready_handoff: true });
    viewer.getRunBrowserSession.mockResolvedValue({ run_id: 'run-1', generation_id: 'gen-current', session_id: 'session', tracks: [] });
    const fetchSpy = vi.spyOn(globalThis, 'fetch').mockResolvedValue(new Response(JSON.stringify({ ok: true }), { status: 200 }));
    try {
      const user = userEvent.setup();
      renderWithProviders(<HandoffWorkbench run={run} />);
      await user.click(await screen.findByText('Manage this version'));
      await user.click(await screen.findByRole('button', { name: 'Prune by role…' }));
      const dialog = screen.getByRole('dialog', { name: 'Prune selected artifact roles' });
      expect(dialog).toBeInTheDocument();
      const input = screen.getByLabelText('Type exact generation ID to authorize');
      await user.click(input);
      await user.keyboard('gen-current');
      expect(input).toHaveValue('gen-current');
      expect(input).toHaveFocus();
      await user.click(screen.getByRole('button', { name: 'Authorize role prune' }));
      await waitFor(() => expect(fetchSpy).toHaveBeenCalledTimes(1));
      const [url, init] = fetchSpy.mock.calls[0];
      expect(url).toBe('/api/v1/runs/run-1/generations');
      expect(init?.method).toBe('DELETE');
      expect(JSON.parse(String(init?.body))).toMatchObject({
        mode: 'artifacts',
        generation_id: 'gen-current',
        manifest_sha256: 'a'.repeat(64),
        artifact_roles: ['intermediate_cache'],
        expected_revision: 1,
      });
    } finally {
      fetchSpy.mockRestore();
    }
  });

  it('refetches selected generation bundle after explicit delete and shows 410 tombstone instead of exports', async () => {
    let deleted = false;
    runs.listRunGenerations.mockImplementation(() => Promise.resolve({
      run_id: 'run-1',
      current_generation_id: 'gen-current',
      generations: deleted
        ? [{ generation_id: 'gen-current', attempt_id: 'attempt-1', manifest_sha256: 'a'.repeat(64), current: true, state: 'deleted' as const, retention_policy: 'standard' as const }]
        : generations,
    }));
    runs.getRunGenerationHandoff.mockImplementation((_run: string, generation: string) => deleted
      ? Promise.reject(new ApiError(410, 'GENERATION_RECLAIMED', 'Generation reclaimed.'))
      : Promise.resolve({ run_id: 'run-1', attempt_id: 'attempt-1', generation_id: generation, manifest_sha256: 'a'.repeat(64), bundle_json: '{}\n', bundle_json_sha256: '0'.repeat(64), consumers: [], issues: [] }));
    runs.listRunArtifacts.mockResolvedValue({ generation_id: 'gen-current', artifacts: [], next_cursor: null });
    runs.listRunQcMetrics.mockResolvedValue({ generation_id: 'gen-current', metrics: [], matrix_columns: [], ready_handoff: true });
    viewer.getRunBrowserSession.mockResolvedValue({ run_id: 'run-1', generation_id: 'gen-current', session_id: 'session', tracks: [] });
    const fetchSpy = vi.spyOn(globalThis, 'fetch').mockImplementation(async () => {
      deleted = true;
      return new Response(JSON.stringify({ ok: true }), { status: 202 });
    });
    try {
      const user = userEvent.setup();
      renderWithProviders(<HandoffWorkbench run={run} />);
      expect(await screen.findByText('Bundle manifest')).toBeInTheDocument();
      expect(screen.getByLabelText(commandLabel)).toHaveValue(currentCommand);
      await user.click(await screen.findByText('Manage this version'));
      await user.click(screen.getByRole('button', { name: 'Explicit delete…' }));
      await user.type(screen.getByLabelText('Type exact generation ID to authorize'), 'gen-current');
      await user.click(screen.getByRole('button', { name: 'Authorize exact delete' }));
      expect(await screen.findByText('Tombstone for gen-current')).toBeInTheDocument();
      expect(screen.getByText('410 GONE — Generation Reclaimed')).toBeInTheDocument();
      expect(screen.queryByText('Bundle manifest')).not.toBeInTheDocument();
      expect(screen.queryByLabelText(commandLabel)).not.toBeInTheDocument();
      expect(screen.queryByRole('button', { name: 'Download bundle.json' })).not.toBeInTheDocument();
    } finally {
      fetchSpy.mockRestore();
    }
  });
});

describe('Pinned result downloads', () => {
  const json = '{ "sample_count": 3, "type": "example" }\n';
  const data = new Blob(['counts\n3\n']);
  const file: RunArtifact = {
    generation_id: 'gen-current', artifact_id: 'counts', filename: 'counts.tsv', size_bytes: data.size, role: 'counts',
    entity_level: 'run', unit: 'count', scaling: 'none', protocol: 'unknown',
  };
  const pinned = {
    run_id: 'run-1', generation_id: 'gen-current', attempt_id: 'attempt-1', manifest_sha256: 'a'.repeat(64),
    bundle_json: json, bundle_json_sha256: 'b'.repeat(64), issues: [], consumers: [],
  };
  const load = async () => {
    const user = userEvent.setup();
    const rendered = renderWithProviders(<HandoffWorkbench run={run} />);
    const download = await screen.findByRole('button', { name: 'Download counts.tsv' });
    return { user, rendered, download };
  };

  beforeEach(() => {
    vi.clearAllMocks();
    vi.spyOn(artifactDownload, 'saveArtifactBlob').mockImplementation(() => undefined);
    vi.spyOn(canonicalVerify, 'downloadCanonicalBytes').mockImplementation(() => undefined);
    runs.listRunGenerations.mockResolvedValue({ run_id: 'run-1', current_generation_id: 'gen-current', generations });
    runs.getRunGenerationHandoff.mockResolvedValue(pinned);
    runs.listRunArtifacts.mockResolvedValue({ generation_id: 'gen-current', artifacts: [file], next_cursor: null });
    runs.downloadRunArtifact.mockResolvedValue(data);
    runs.listRunQcMetrics.mockResolvedValue({ generation_id: 'gen-current', metrics: [], matrix_columns: [], ready_handoff: true });
    viewer.getRunBrowserSession.mockResolvedValue({ run_id: 'run-1', generation_id: 'gen-current', session_id: 'session', tracks: [] });
  });
  afterEach(() => { vi.restoreAllMocks(); });

  const delivery = { profile: 'delivery', status: 'ready', member_artifact_ids: ['counts'] };
  const counts = { role: 'counts', artifact_id: 'counts', published: ['B', 'A'], excluded_trim: [], excluded_mapping: [], unknown: [] };
  const tpm = { ...counts, role: 'tpm', artifact_id: 'tpm', published: ['A'], excluded_mapping: [{ sample_id: 'B', evidence_ids: ['stats'] }] };
  const qc = {
    generation_id: 'gen-current', ready_handoff: true, matrix_columns: ['B', 'A'], matrix_membership: [counts, tpm],
    metrics: [{ sample_id: 'B', membership: 'unknown', metric: 'trim', value: '0', reason_code: null }],
  };
  const noMatrices = {
    generation_id: 'gen-current', ready_handoff: true, matrix_columns: [], matrix_membership: [],
    metrics: [{ scope: { kind: 'run' }, sample_id: '', membership: 'unknown', metric: 'fragments', value: '17', reason_code: null }],
  };
  const track = { generation_id: 'gen-current', artifact_id: 'reads', name: 'Reads', format: 'bam', status: 'ready', data_size: 25, index_size: 16 };
  const session = { run_id: 'run-1', generation_id: 'gen-current', session_id: 'session', tracks: [track] };

  it('compares only distinct samples with matching measurements and keeps the raw table before files', async () => {
    const metric = { sample_id: 'S1', membership: 'published', metric: 'Depth', unit: 'reads', value: '3.100', reason_code: null };
    runs.listRunQcMetrics.mockResolvedValue({ ...noMatrices, metrics: [
      metric, { ...metric, sample_id: 'S10', value: 0 }, { ...metric, sample_id: 'S3', unit: 'pairs' },
      { ...metric, sample_id: 'S4', scope: { kind: 'experiment', id: 'S4' } },
      { ...metric, sample_id: 'S5', value: null, status: 'missing' },
      { ...metric, sample_id: 'S6', scope: { kind: 'sample', id: 'S7' } },
    ] });
    await load();
    const summary = within(screen.getByRole('region', { name: 'Sample measurements' }));
    expect(summary.getByText('3.100')).toBeVisible();
    expect(summary.getByText('0')).toBeVisible();
    expect(summary.getByText('Missing')).toBeVisible();
    expect(summary.queryByText(/S[3467]/)).toBeNull();
    const table = screen.getByRole('table', { name: 'QC measurements' });
    expect(table.compareDocumentPosition(screen.getByRole('region', { name: 'Result files' })) & Node.DOCUMENT_POSITION_FOLLOWING).toBeTruthy();
    expect(runs.downloadRunArtifact).not.toHaveBeenCalled();
  });

  it('keeps a single current result pinned and scales percentages to 100 without repeating published', async () => {
    runs.listRunGenerations.mockResolvedValue({ run_id: run.run_id, current_generation_id: 'gen-current', generations: [generations[0]] });
    const metric = { sample_id: 'S1', membership: 'published', metric: 'Mapped', unit: '%', value: '92.80', reason_code: null };
    runs.listRunQcMetrics.mockResolvedValue({ ...noMatrices, metrics: [metric, { ...metric, sample_id: 'S2', value: '82.00' }] });
    await load();
    expect(screen.queryByLabelText('Result version')).toBeNull();
    const summary = within(screen.getByRole('region', { name: 'Sample measurements' }));
    expect(summary.getByText('92.80').querySelector('rect')).toHaveAttribute('width', '92.8');
    expect(summary.getByText('Scale · 0–100%')).toBeVisible();
    expect(summary.queryByText('Membership')).toBeNull();
    await userEvent.click(screen.getByText('Quality checks · 2 measurements'));
    expect(within(screen.getByRole('table', { name: 'QC measurements' })).getByRole('columnheader', { name: 'Membership' })).toBeVisible();
    await userEvent.click(screen.getByText('Result version and original JSON'));
    expect(within(screen.getByLabelText('Pinned generation')).getByText('gen-current')).toBeVisible();
  });

  it('retains exceptions alongside measured samples', async () => {
    const metric = { sample_id: 'S1', membership: 'published', metric: 'Depth', unit: 'reads', value: '10', reason_code: null };
    runs.listRunQcMetrics.mockResolvedValue({ ...noMatrices, metrics: [
      metric, { ...metric, sample_id: 'S2', membership: 'excluded_trim', value: '5' },
    ] });
    await load();
    const summary = within(screen.getByRole('region', { name: 'Sample measurements' }));
    expect(summary.getByText('excluded trim')).toBeVisible();
    expect(summary.getByText('5').querySelector('rect')).toHaveAttribute('width', '50');
  });

  it('does not pick a winner for duplicate sample measurements', async () => {
    const metric = { sample_id: 'S1', membership: 'published', metric: 'Depth', unit: 'reads', value: '3', reason_code: null };
    runs.listRunQcMetrics.mockResolvedValue({ ...noMatrices, metrics: [
      metric, { ...metric, value: '4' }, { ...metric, sample_id: 'S2' },
    ] });
    await load();
    expect(screen.queryByRole('region', { name: 'Sample measurements' })).toBeNull();
    expect(within(screen.getByRole('table', { name: 'QC measurements' })).getAllByRole('row')).toHaveLength(4);
  });

  it('offers only a declared, available report when there is no QC and downloads the pinned original on demand', async () => {
    const report = { ...file, role: 'summary_report', artifact_id: 'summary', filename: 'report.html' };
    runs.listRunArtifacts.mockResolvedValue({ generation_id: 'gen-current', artifacts: [
      report, { ...file, filename: 'misleading_report.html' },
      { ...report, artifact_id: 'reclaimed', availability: 'pruned' },
    ], next_cursor: null });
    renderWithProviders(<HandoffWorkbench run={run} />);
    const reports = within(await screen.findByRole('region', { name: 'Reports' }));
    expect(reports.getAllByRole('button')).toHaveLength(1);
    expect(screen.queryByText(/Quality checks|Matrix membership|Browser tracks/)).toBeNull();
    expect(document.querySelector('iframe, object, embed')).toBeNull();
    expect(runs.downloadRunArtifact).not.toHaveBeenCalled();
    await userEvent.click(reports.getByRole('button', { name: /Download report · report.html/ }));
    expect(runs.downloadRunArtifact).toHaveBeenCalledWith('run-1', 'summary', { generation_id: 'gen-current' }, expect.anything());
    expect(artifactDownload.saveArtifactBlob).toHaveBeenCalledWith(data, 'report.html');
  });

  it('withdraws a denied report shortcut while its file group is filtered out', async () => {
    const report = { ...file, role: 'qc_report', artifact_id: 'summary', filename: 'report.html' };
    runs.listRunArtifacts.mockResolvedValue({ generation_id: 'gen-current', artifacts: [report, file], next_cursor: null });
    runs.downloadRunArtifact.mockRejectedValueOnce(new ApiError(403, 'FORBIDDEN', 'private diagnostic'));
    renderWithProviders(<HandoffWorkbench run={run} />);
    await userEvent.type(await screen.findByLabelText('Search result files'), 'counts');
    await userEvent.click(screen.getByRole('button', { name: /Download report · report.html/ }));
    expect(await screen.findByText('Report unavailable · report.html')).toBeVisible();
    expect(screen.queryByRole('region', { name: 'Reports' })).toBeNull();
    expect(screen.queryByText('private diagnostic')).toBeNull();
    expect(artifactDownload.saveArtifactBlob).not.toHaveBeenCalled();
  });

  it('copies only the pinned manifest command without requests or a change to QC readiness', async () => {
    runs.listRunQcMetrics.mockResolvedValue({ ...noMatrices, ready_handoff: false });
    const { user } = await load();
    const write = vi.spyOn(navigator.clipboard, 'writeText').mockResolvedValue(undefined);
    const fetchSpy = vi.spyOn(globalThis, 'fetch');
    await user.click(screen.getByText('Verify this version offline'));
    const field = screen.getByRole('textbox', { name: commandLabel });
    expect(field).toHaveAttribute('readonly');
    expect(field).toHaveValue(currentCommand);
    expect(screen.getByText(/root of the complete generation/)).toHaveTextContent(/bundle.json alone nor a ZIP of selected files/);
    expect(write).not.toHaveBeenCalled();
    await user.click(screen.getByRole('button', { name: 'Copy verification command' }));
    expect(write).toHaveBeenCalledTimes(1);
    expect(write).toHaveBeenCalledWith(currentCommand);
    expect(await screen.findByText('Verification command copied.')).toBeVisible();
    expect(screen.getByLabelText('Current handoff')).toHaveTextContent('Blocked');
    expect(fetchSpy).not.toHaveBeenCalled();
    expect(runs.downloadRunArtifact).not.toHaveBeenCalled();
    expect(runs.getRunGenerationHandoff).toHaveBeenCalledTimes(1);
    expect(runs.listRunArtifacts).toHaveBeenCalledTimes(1);
  });

  it.each(['denied', 'unavailable'])('selects the full command for manual copying when clipboard access is %s', async (access) => {
    const { user } = await load();
    if (access === 'denied') vi.spyOn(navigator.clipboard, 'writeText').mockRejectedValue(new Error('denied'));
    else vi.spyOn(navigator as Partial<Navigator>, 'clipboard', 'get').mockReturnValueOnce(undefined);
    await user.click(screen.getByText('Verify this version offline'));
    await user.click(screen.getByRole('button', { name: 'Copy verification command' }));
    expect(await screen.findByText(/Copy the command manually/)).toBeVisible();
    const field = screen.getByRole('textbox', { name: commandLabel });
    expect(field).toHaveFocus();
    expect(field).toHaveValue(currentCommand);
    expect(field).toHaveProperty('selectionStart', 0);
    expect(field).toHaveProperty('selectionEnd', currentCommand.length);
    expect(screen.queryByText('Verification command copied.')).not.toBeInTheDocument();
  });

  it('rejects a missing manifest digest before using the generation pin', async () => {
    runs.listRunGenerations.mockResolvedValue({
      run_id: run.run_id, current_generation_id: 'gen-current', generations: [{ ...generations[0], manifest_sha256: null }],
    });
    renderWithProviders(<HandoffWorkbench run={run} />);
    expect(await screen.findByRole('alert')).toHaveTextContent('Manifest digest unavailable');
    expect(screen.queryByLabelText(commandLabel)).not.toBeInTheDocument();
    expect(runs.getRunGenerationHandoff).not.toHaveBeenCalled();
  });

  it.each(['', 'A'.repeat(64), 'a'.repeat(63), 'g'.repeat(64), 'a'.repeat(64) + '\n', 'a'.repeat(64) + ' && echo x'])(
    'never builds a command from an invalid manifest digest even if both responses match (%#)', async (manifest_sha256) => {
      runs.listRunGenerations.mockResolvedValue({
        run_id: run.run_id, current_generation_id: 'gen-current', generations: [{ ...generations[0], manifest_sha256 }],
      });
      runs.getRunGenerationHandoff.mockResolvedValue({ ...pinned, manifest_sha256 });
      await load();
      expect(screen.queryByLabelText(commandLabel)).not.toBeInTheDocument();
      expect(screen.queryByText('Verify this version offline')).not.toBeInTheDocument();
    });

  it.each([
    { pruned_artifact_ids: ['other'] },
    { issues: [{ code: 'ARTIFACT_PRUNED', severity: 'warning', message: 'File reclaimed.' }] },
    { handoffs: [delivery, { ...delivery, profile: 'other', member_artifact_ids: ['absent'] }] },
    { handoffs: [delivery, { profile: 'other', status: 'blocked', reason_codes: ['ARTIFACT_PRUNED'] }] },
  ])('withholds offline verification even when a surviving profile remains ready (%#)', async (overrides) => {
    runs.getRunGenerationHandoff.mockResolvedValue({ ...pinned, handoffs: [delivery], ...overrides });
    const { user } = await load();
    if (overrides.handoffs?.some(item => item.status === 'blocked')) {
      expect(screen.getByText('Some downstream handoffs are blocked')).toBeVisible();
      await user.click(screen.getByText('Handoff details'));
      expect(screen.getByText('other · Blocked · ARTIFACT_PRUNED')).toBeVisible();
    } else {
      await user.click(screen.getByText('Ready for handoff'));
    }
    expect(screen.getByText('delivery · Ready')).toBeVisible();
    expect(screen.queryByLabelText(commandLabel)).not.toBeInTheDocument();
  });

  it('withdraws the command after a track reports 410 without revoking a surviving data file or changing QC', async () => {
    viewer.getRunBrowserSession.mockResolvedValue(session);
    viewer.readRunBrowserTrackBytes.mockRejectedValueOnce(new ApiError(410, 'ARTIFACT_PRUNED', 'gone'));
    runs.getRunGenerationHandoff.mockResolvedValue({ ...pinned, handoffs: [delivery] });
    const { user, download } = await load();
    expect(screen.getByLabelText(commandLabel)).toHaveValue(currentCommand);
    await user.click(screen.getByRole('button', { name: 'Range 0–24' }));
    expect(await screen.findByRole('alert')).toHaveTextContent('File reclaimed');
    expect(screen.queryByLabelText(commandLabel)).not.toBeInTheDocument();
    expect(screen.getByText('Ready for handoff')).toBeVisible();
    expect(download).toBeEnabled();
  });

  it('uses current profiles and per-matrix evidence while preserving the cross-matrix summary', async () => {
    runs.getRunGenerationHandoff.mockResolvedValue({ ...pinned, handoffs: [
      delivery, { profile: 'downstream', status: 'blocked', reason_codes: ['MISSING_ROLE.absent'] },
    ] });
    runs.listRunQcMetrics.mockResolvedValue(qc);
    await load();
    const current = screen.getByLabelText('Current handoff');
    expect(current).toHaveTextContent('Current handoff · Ready');
    expect(current).toHaveTextContent('delivery · Ready');
    expect(screen.getByText('Some downstream handoffs are blocked')).toBeVisible();
    expect(screen.getByText('Required outputs are missing.')).toBeVisible();
    expect(screen.getByText(/MISSING_ROLE.absent/)).not.toBeVisible();
    await userEvent.click(screen.getByText('Handoff details'));
    expect(screen.getByText('delivery · Ready')).toBeVisible();
    expect(screen.getByText(/MISSING_ROLE.absent/)).toBeVisible();
    expect(screen.queryByText('Downstream handoff blocked')).not.toBeInTheDocument();
    expect(current).toHaveTextContent('downstream · Blocked · MISSING_ROLE.absent');
    expect(screen.queryByText(/membership is unknown|unknown matrix membership/)).not.toBeInTheDocument();
    expect(screen.getByText(/counts · Published 2/)).toHaveTextContent('Unknown 0');
    expect(screen.getByText(/tpm · Published 1/)).toHaveTextContent('Excluded at mapping 1 · Unknown 0');
    expect(within(screen.getByRole('table', { name: 'QC measurements' })).getByText('unknown')).toBeVisible();
  });

  it('keeps a run measurement visible without blocking a ready profile when no matrices are enabled', async () => {
    runs.getRunGenerationHandoff.mockResolvedValue({ ...pinned, handoffs: [
      { ...delivery, profile: 'results' },
      { profile: 'lanes', status: 'blocked', reason_codes: ['MISSING_OWNER.lanes.s000001'] },
    ] });
    runs.listRunQcMetrics.mockResolvedValue(noMatrices);
    await load();
    const current = screen.getByLabelText('Current handoff');
    expect(current).toHaveTextContent('Current handoff · Ready');
    expect(current).toHaveTextContent('results · Ready');
    expect(current).toHaveTextContent('lanes · Blocked · MISSING_OWNER.lanes.s000001');
    expect(screen.queryByText(/membership is unknown|unknown matrix membership/)).not.toBeInTheDocument();
    const row = screen.getByRole('row', { name: /fragments/ });
    expect(within(row).queryByText('unknown')).toBeNull();
    await userEvent.click(screen.getByText('QC details'));
    expect(screen.getByText('Recorded membership · unknown')).toBeVisible();
    expect(within(row).getByText('17')).toBeVisible();
  });

  it.each([
    { ready_handoff: false }, { ready_handoff: undefined },
  ])('still requires explicit QC readiness without matrices (%#)', async (overrides) => {
    runs.getRunGenerationHandoff.mockResolvedValue({ ...pinned, handoffs: [delivery] });
    runs.listRunQcMetrics.mockResolvedValue({ ...noMatrices, ...overrides });
    await load();
    expect(screen.getByLabelText('Current handoff')).not.toHaveTextContent('Ready');
    expect(screen.queryByText('Ready for handoff')).not.toBeInTheDocument();
    expect(screen.queryByText(/membership is unknown|unknown matrix membership/)).not.toBeInTheDocument();
  });

  it.each([
    { matrix_membership: [counts, { ...tpm, excluded_mapping: [], unknown: ['B'] }], metrics: [] },
    { matrix_membership: undefined }, { matrix_membership: [] },
    { ...noMatrices, matrix_membership: undefined },
    { ...noMatrices, matrix_columns: ['A'] },
  ])('still blocks real or legacy unknown membership (%#)', async (overrides) => {
    runs.getRunGenerationHandoff.mockResolvedValue({ ...pinned, handoffs: [delivery] });
    runs.listRunQcMetrics.mockResolvedValue({ ...qc, ...overrides });
    await load();
    expect(screen.getByText('Downstream handoff blocked')).toBeVisible();
    expect(screen.getByText(/membership is unknown|unknown matrix membership/)).toBeVisible();
    expect(screen.getByLabelText('Current handoff')).not.toHaveTextContent('Ready');
    expect(screen.queryByText('Ready for handoff')).not.toBeInTheDocument();
  });

  it.each([
    { ready_handoff: false }, { ready_handoff: undefined },
    { matrix_membership: [], metrics: [] },
    { matrix_membership: undefined, metrics: [] },
    { matrix_membership: [counts, { ...tpm, unknown: undefined }] },
    { matrix_membership: [counts, { ...tpm, excluded_mapping: [] }] },
    { matrix_membership: [counts, { ...tpm, published: ['A', 'B'] }] },
  ])('never upgrades negative or incomplete matrix evidence (%#)', async (overrides) => {
    runs.getRunGenerationHandoff.mockResolvedValue({ ...pinned, handoffs: [delivery] });
    runs.listRunQcMetrics.mockResolvedValue({ ...qc, ...overrides });
    await load();
    expect(screen.getByLabelText('Current handoff')).not.toHaveTextContent('Ready');
    expect(screen.queryByText('Ready for handoff')).not.toBeInTheDocument();
  });

  it.each([
    { handoffs: undefined }, { handoffs: [] }, { handoffs: [{ ...delivery, member_artifact_ids: [] }] },
    { handoffs: [{ profile: 'delivery', status: 'blocked', reason_codes: ['MISSING_OWNER.reads.B'] }] },
    { handoffs: [{ ...delivery, member_artifact_ids: ['missing'] }] },
    { handoffs: [{ ...delivery, member_artifact_ids: ['counts', 'index'] }], pruned_artifact_ids: ['index'] },
  ])('does not infer a usable profile from the original JSON or the QC flag alone (%#)', async (overrides) => {
    runs.getRunGenerationHandoff.mockResolvedValue({ ...pinned, bundle_json: JSON.stringify({ handoffs: [delivery] }), ...overrides });
    runs.listRunQcMetrics.mockResolvedValue(qc);
    await load();
    expect(screen.getByLabelText('Current handoff')).not.toHaveTextContent('Ready');
    expect(screen.queryByText('Ready for handoff')).not.toBeInTheDocument();
    expect(screen.queryByText(/membership is unknown|unknown matrix membership/)).not.toBeInTheDocument();
  });

  it('removes stale controls during a prune refresh and keeps the operation receipt', async () => {
    viewer.getRunBrowserSession.mockResolvedValue(session);
    const { user } = await load();
    let finish!: (value: typeof pinned) => void;
    const late = new Promise<typeof pinned>((resolve) => { finish = resolve; });
    runs.getRunGenerationHandoff.mockReturnValueOnce(late);
    runs.listRunArtifacts.mockResolvedValue({ generation_id: 'gen-current', artifacts: [{ ...file, availability: 'pruned' }], next_cursor: null });
    viewer.getRunBrowserSession.mockResolvedValue({ ...session, tracks: [] });
    vi.spyOn(globalThis, 'fetch').mockResolvedValue(new Response(null, { status: 202 }));
    await user.click(await screen.findByText('Manage this version'));
    await user.click(screen.getByRole('button', { name: 'Prune by role…' }));
    await user.type(screen.getByLabelText('Type exact generation ID to authorize'), 'gen-current');
    await user.click(screen.getByRole('button', { name: 'Authorize role prune' }));
    expect(await screen.findByText('Loading result files…')).toBeVisible();
    expect(screen.queryByLabelText(commandLabel)).not.toBeInTheDocument();
    expect(screen.queryByRole('button', { name: /Download|Range/ })).not.toBeInTheDocument();
    await act(async () => { finish(pinned); await late; });
    expect(await screen.findByText('Unavailable · File reclaimed.')).toBeVisible();
    expect(screen.queryByLabelText(commandLabel)).not.toBeInTheDocument();
    expect(screen.getByText('Role pruning accepted.')).toBeVisible();
  });

  it.each(['inventory', 'handoff', 'page'])('prevents a known pruned download from %s evidence and keeps the data file', async (source) => {
    const user = userEvent.setup();
    const removed = { pruned_artifact_ids: ['index'] };
    const index = { ...file, artifact_id: 'index', filename: 'reads.bai', availability: source === 'inventory' ? 'pruned' : 'present' };
    runs.listRunArtifacts
      .mockResolvedValueOnce({ generation_id: 'gen-current', artifacts: [file], next_cursor: 'next', ...(source === 'page' && removed) })
      .mockResolvedValueOnce({ generation_id: 'gen-current', artifacts: [index], next_cursor: null });
    const original = JSON.stringify({ handoffs: [delivery] });
    runs.getRunGenerationHandoff.mockResolvedValue({
      ...pinned, bundle_json: original, ...(source === 'handoff' && removed),
      handoffs: [{ profile: 'delivery', status: 'blocked', reason_codes: ['ARTIFACT_PRUNED'] }],
    });
    runs.listRunQcMetrics.mockResolvedValue({ ...qc, ready_handoff: false });
    viewer.getRunBrowserSession.mockResolvedValue({ ...session, unavailable: [{ artifact_id: 'reads', reason_code: 'ARTIFACT_PRUNED' }] });
    vi.spyOn(canonicalVerify, 'verifyCanonicalBytes').mockResolvedValue({ status: 'verified', digest: pinned.bundle_json_sha256 });
    renderWithProviders(<HandoffWorkbench run={run} />);
    await user.click(await screen.findByRole('button', { name: 'Load more files' }));
    expect(await screen.findByText('Unavailable · File reclaimed.')).toBeVisible();
    expect(screen.queryByRole('button', { name: /Download reads.bai/ })).not.toBeInTheDocument();
    expect(screen.queryByRole('link', { name: 'Open pinned track' })).not.toBeInTheDocument();
    expect(screen.getByLabelText('Current handoff')).toHaveTextContent('delivery · Blocked · ARTIFACT_PRUNED');
    expect(screen.getByLabelText('Current handoff')).not.toHaveTextContent('Ready');
    expect(screen.queryByText('Ready for handoff')).not.toBeInTheDocument();
    expect(screen.getByText('bundle.json SHA-256 Verified')).toBeVisible();
    await user.click(screen.getByRole('button', { name: 'Download bundle.json' }));
    expect(canonicalVerify.downloadCanonicalBytes).toHaveBeenCalledWith(original, 'gen-current');
    expect(runs.downloadRunArtifact).not.toHaveBeenCalled();
    await user.click(screen.getByRole('button', { name: 'Download counts.tsv (counts)' }));
    expect(runs.downloadRunArtifact).toHaveBeenCalledTimes(1);
    expect(artifactDownload.saveArtifactBlob).toHaveBeenCalledWith(data, 'counts.tsv');
  });

  it.each([[1, 0], [25, 24], [1023, 1022], [1024, 1023], [1025, 1023], [1000000, 1023]])(
    'bounds the generation-pinned Range and saved bytes for a %i byte track', async (size, end) => {
      viewer.getRunBrowserSession.mockResolvedValue({ ...session, tracks: [{ ...track, data_size: size }] });
      const bytes = new Blob([new Uint8Array(end + 1)]);
      viewer.readRunBrowserTrackBytes.mockResolvedValue(bytes);
      const { user } = await load();
      await user.click(screen.getByRole('button', { name: `Range 0–${end}` }));
      expect(viewer.readRunBrowserTrackBytes).toHaveBeenCalledWith('run-1', 'reads', 'gen-current', 'data', {
        headers: { Range: `bytes=0-${end}` }, signal: expect.any(AbortSignal),
      });
      expect(artifactDownload.saveArtifactBlob).toHaveBeenCalledWith(bytes, 'reads.range.bin');
    });

  it.each([0, -1, 0.5, null, undefined, NaN, Infinity, Number.MAX_SAFE_INTEGER + 1])('offers no Range for size %s', async (size) => {
    viewer.getRunBrowserSession.mockResolvedValue({ ...session, tracks: [{ ...track, data_size: size }] });
    await load();
    expect(screen.queryByRole('button', { name: /Range/ })).not.toBeInTheDocument();
    expect(viewer.readRunBrowserTrackBytes).not.toHaveBeenCalled();
  });

  it('rejects short responses and drops delayed Range bytes when switching generations', async () => {
    viewer.getRunBrowserSession.mockResolvedValue(session);
    let finish!: (bytes: Blob) => void;
    const pending = new Promise<Blob>((resolve) => { finish = resolve; });
    viewer.readRunBrowserTrackBytes.mockResolvedValueOnce(new Blob(['short'])).mockReturnValueOnce(pending);
    const { user } = await load();
    const button = screen.getByRole('button', { name: 'Range 0–24' });
    await user.click(button);
    expect(await screen.findByRole('alert')).toHaveTextContent('File size differs');
    await user.click(button);
    runs.getRunGenerationHandoff.mockRejectedValueOnce(new ApiError(410, 'GENERATION_RECLAIMED', 'Gone.'));
    await user.selectOptions(screen.getByLabelText('Result version'), 'gen-old');
    expect(await screen.findByText('Tombstone for gen-old')).toBeVisible();
    expect(viewer.readRunBrowserTrackBytes.mock.calls[1][4].signal.aborted).toBe(true);
    await act(async () => { finish(new Blob([new Uint8Array(25)])); await pending; });
    expect(artifactDownload.saveArtifactBlob).not.toHaveBeenCalled();
  });

  it('keeps a retained historical generation pinned while an earlier response resolves, then refreshes on return', async () => {
    const old = { ...generations[1], state: 'retained' };
    runs.listRunGenerations.mockResolvedValue({ run_id: run.run_id, current_generation_id: 'gen-current', generations: [generations[0], old] });
    runs.getRunGenerationHandoff.mockResolvedValue({ ...pinned, handoffs: [delivery] });
    runs.listRunQcMetrics.mockResolvedValue(qc);
    viewer.getRunBrowserSession.mockResolvedValue(session);
    const { user } = await load();
    const picker = screen.getByLabelText('Result version');
    const current = () => screen.getByLabelText('Current handoff');
    expect(current()).toHaveTextContent('delivery · Ready');
    expect(screen.getByLabelText(commandLabel)).toHaveValue(currentCommand);
    const historic = { ...pinned, ...old, handoffs: [] };
    const oldFile = { ...file, generation_id: old.generation_id, filename: 'old.tsv' };
    const oldFiles = { generation_id: old.generation_id, artifacts: [oldFile], next_cursor: null };
    const useOld = () => {
      runs.getRunGenerationHandoff.mockResolvedValueOnce(historic);
      runs.listRunArtifacts.mockResolvedValueOnce(oldFiles);
      runs.listRunQcMetrics.mockResolvedValueOnce({ ...qc, generation_id: old.generation_id, matrix_membership: undefined, ready_handoff: false });
      viewer.getRunBrowserSession.mockResolvedValueOnce({ ...session, generation_id: old.generation_id, tracks: [] });
    };
    useOld();
    await user.selectOptions(picker, old.generation_id);
    await user.click(await screen.findByRole('button', { name: 'Download old.tsv' }));
    const historicCommand = `helixweave bundle verify . --manifest-sha256 ${old.manifest_sha256} --json`;
    expect(screen.getByLabelText(commandLabel)).toHaveValue(historicCommand);
    expect(runs.downloadRunArtifact).toHaveBeenCalledWith(run.run_id, 'counts', { generation_id: old.generation_id }, expect.anything());
    let finish!: (value: typeof pinned) => void;
    const late = new Promise<typeof pinned>((resolve) => { finish = resolve; });
    runs.getRunGenerationHandoff.mockReturnValueOnce(late);
    await user.selectOptions(picker, 'gen-current');
    expect(screen.queryByLabelText(commandLabel)).not.toBeInTheDocument();
    expect(screen.queryByRole('button', { name: /Download|Range/ })).not.toBeInTheDocument();
    useOld();
    await user.selectOptions(picker, old.generation_id);
    expect(await screen.findByText('Sample membership is unknown for 1 measurement.')).toBeVisible();
    expect(runs.getRunGenerationHandoff.mock.calls[2][3].signal.aborted).toBe(true);
    await act(async () => { finish(pinned); await late; });
    expect(picker).toHaveValue(old.generation_id);
    expect(screen.getByLabelText(commandLabel)).toHaveValue(historicCommand);
    expect(current()).not.toHaveTextContent('Ready');
    expect(screen.queryByRole('link', { name: 'Open pinned track' })).not.toBeInTheDocument();
    runs.getRunGenerationHandoff.mockResolvedValue({ ...pinned, handoffs: [
      { profile: 'delivery', status: 'blocked', reason_codes: ['ARTIFACT_PRUNED'] },
    ], pruned_artifact_ids: ['counts'] });
    runs.listRunQcMetrics.mockResolvedValue({ ...qc, ready_handoff: false });
    viewer.getRunBrowserSession.mockResolvedValue({ ...session, tracks: [], unavailable: [{ artifact_id: 'reads', reason_code: 'ARTIFACT_PRUNED' }] });
    await user.selectOptions(picker, 'gen-current');
    expect(await screen.findByText('Unavailable · File reclaimed.')).toBeVisible();
    expect(current()).toHaveTextContent('delivery · Blocked · ARTIFACT_PRUNED');
    expect(screen.queryByLabelText(commandLabel)).not.toBeInTheDocument();
    expect(screen.queryByRole('button', { name: /Download counts|Range/ })).not.toBeInTheDocument();
    expect(runs.downloadRunArtifact).toHaveBeenCalledTimes(1);
  });

  it('requests the exact file by run, artifact and generation, separately from the original JSON', async () => {
    runs.getRunGenerationHandoff.mockResolvedValue({ ...pinned, handoffs: [delivery] });
    vi.spyOn(canonicalVerify, 'verifyCanonicalBytes').mockResolvedValue({ status: 'verified', digest: pinned.bundle_json_sha256 });
    const { user, download } = await load();
    const manifest = screen.getByRole('region', { name: 'Bundle manifest' });
    expect(await within(manifest).findByText('bundle.json SHA-256 Verified')).toBeVisible();
    expect(canonicalVerify.verifyCanonicalBytes).toHaveBeenCalledWith(json, pinned.bundle_json_sha256);
    expect(screen.getByText('Ready for handoff')).toBeVisible();
    await user.click(download);
    expect(runs.downloadRunArtifact).toHaveBeenCalledTimes(1);
    expect(runs.downloadRunArtifact).toHaveBeenCalledWith('run-1', 'counts', { generation_id: 'gen-current' }, expect.anything());
    expect(artifactDownload.saveArtifactBlob).toHaveBeenCalledWith(data, 'counts.tsv');
    expect(canonicalVerify.downloadCanonicalBytes).not.toHaveBeenCalled();
    expect(await screen.findByText('Sent to browser')).toBeVisible();
    await user.click(screen.getByRole('button', { name: 'Download bundle.json' }));
    expect(canonicalVerify.downloadCanonicalBytes).toHaveBeenCalledWith(json, 'gen-current');
    expect(await screen.findByText('Manifest sent to browser')).toBeVisible();
    expect(runs.downloadRunArtifact).toHaveBeenCalledTimes(1);
  });

  it('disambiguates duplicate filenames across pages and never treats a partial page as a single result', async () => {
    const user = userEvent.setup();
    runs.getRunGenerationHandoff.mockResolvedValue({ ...pinned, handoffs: [{ ...delivery, member_artifact_ids: ['other'] }] });
    runs.listRunQcMetrics.mockResolvedValue(qc);
    runs.listRunArtifacts
      .mockResolvedValueOnce({ generation_id: 'gen-current', artifacts: [file], next_cursor: 'second-page' })
      .mockResolvedValueOnce({ generation_id: 'gen-current', artifacts: [{ ...file, artifact_id: 'other' }], next_cursor: null });
    renderWithProviders(<HandoffWorkbench run={run} />);
    expect(await screen.findByRole('button', { name: 'Download counts.tsv (counts)' })).toBeVisible();
    expect(screen.getByLabelText('Current handoff')).toHaveTextContent('delivery · Ready');
    await user.click(screen.getByRole('button', { name: 'Load more files' }));
    expect(runs.listRunArtifacts).toHaveBeenLastCalledWith('run-1', { generation_id: 'gen-current', cursor: 'second-page' }, expect.anything());
    await user.click(await screen.findByRole('button', { name: 'Download counts.tsv (other)' }));
    expect(screen.getByLabelText('Current handoff')).toHaveTextContent('delivery · Ready');
    expect(runs.downloadRunArtifact).toHaveBeenCalledWith('run-1', 'other', { generation_id: 'gen-current' }, expect.anything());
    expect(screen.queryByRole('button', { name: 'Load more files' })).not.toBeInTheDocument();
  });

  const signalFile = {
    ...file, artifact_id: 'bw', filename: 'signal.bw', scope: { kind: 'sample', id: 'S1' }, format_profile: 'bigwig',
  };

  const measurement = { ...qc.metrics[0], sample_id: 'S1', metric: 'Depth' };

  it.each([true, false])('keeps a single original and offers only its available pinned track (ready %s)', async ready => {
    viewer.getRunBrowserSession.mockResolvedValue({
      ...session, tracks: [track, { ...track, artifact_id: 'counts' }],
      unavailable: ready ? [] : [{ artifact_id: 'counts', reason_code: 'ARTIFACT_PRUNED' }],
    });
    runs.listRunQcMetrics.mockResolvedValue({ ...noMatrices, metrics: [{ ...measurement, source_artifact_id: 'counts' }] });
    const { user } = await load();
    const files = within(screen.getByRole('region', { name: 'Result files' }));
    await user.click(screen.getByRole('button', { name: 'Sample files' }));
    expect(files.getByText(/No files are listed for this sample/)).toBeVisible();
    expect(files.queryByRole('heading', { name: 'counts.tsv' })).not.toBeInTheDocument();
    await user.click(screen.getByRole('button', { name: 'Metric source' }));
    const link = files.queryByRole('link', { name: 'Open pinned track' });
    if (ready) expect(link).toHaveAttribute('href', '/viewer.html?run_id=run-1&generation_id=gen-current&artifact_id=counts');
    else expect(link).not.toBeInTheDocument();
    expect(files.getByRole('button', { name: 'Download counts.tsv' })).toBeEnabled();
    expect(runs.downloadRunArtifact).not.toHaveBeenCalled();
  });

  it.each([200, 403])('reuses the pinned report for its recorded source and honors preview access (%i)', async status => {
    const user = userEvent.setup();
    const text = '\tDepth\ns000001\t0\n';
    vi.spyOn(qualityReport, 'reportView').mockReturnValue({
      contract: 'synthetic', source_role: 'counts', format_profile: 'summary',
      columns: [{ name: 'Depth', unit: 'count', metric: 'Depth', ownerRole: 'signal' }],
      summary: [{ column: 'Depth', label: 'Depth' }], groups: [],
    });
    const source = { ...file, scope: { kind: 'run' }, format_profile: 'summary', size_bytes: text.length,
      sha256: createHash('sha256').update(text).digest('hex') };
    const witness = { ...signalFile, role: 'signal', artifact_id: 'signal.s000001' };
    runs.listRunArtifacts.mockResolvedValue({ generation_id: 'gen-current', artifacts: [source, witness], next_cursor: null });
    runs.listRunQcMetrics.mockResolvedValue({ ...noMatrices, metrics: [
      { ...measurement, source_artifact_id: 'counts', unit: 'count', status: 'measured' },
    ] });
    if (status === 403) runs.downloadRunArtifact.mockRejectedValueOnce(new ApiError(403, 'FORBIDDEN', 'denied'));
    else runs.downloadRunArtifact.mockResolvedValueOnce({ size: text.length, text: async () => text });
    renderWithProviders(<HandoffWorkbench run={run} />);
    const report = await screen.findByRole('region', { name: 'Workflow report' });
    if (status === 403) {
      expect(await screen.findByText('Source unavailable')).toBeVisible();
      expect(screen.queryByRole('button', { name: /Metric source|Download original/ })).not.toBeInTheDocument();
      expect(screen.getByLabelText('Select file counts')).toBeDisabled();
      expect(screen.getByRole('button', { name: 'Sample files' })).toBeEnabled();
    } else {
      expect(await within(report).findByRole('table', { name: 'Sample summary' })).toBeVisible();
      await user.click(screen.getByRole('button', { name: 'Metric source' }));
      expect(report).toHaveFocus();
      expect(within(report).getByRole('button', { name: 'Download original (counts.tsv)' })).toBeEnabled();
      expect(screen.queryAllByLabelText(/^Select file /)).toHaveLength(1);
      expect(screen.getByLabelText('Select file counts')).toBeEnabled();
    }
    expect(runs.downloadRunArtifact).toHaveBeenCalledTimes(1);
    expect(runs.downloadRunArtifact).toHaveBeenCalledWith('run-1', 'counts', { generation_id: 'gen-current' }, expect.anything());
  });

  it('keeps exact sample IDs and independent source IDs even with conflicting manual filters', async () => {
    const user = userEvent.setup();
    const spaced = { ...signalFile, artifact_id: 'spaced', scope: { kind: 'sample', id: 'S1 ' } };
    runs.listRunArtifacts.mockResolvedValue({
      generation_id: 'gen-current', artifacts: [signalFile, spaced, file, { ...file, artifact_id: 'other' }], next_cursor: null,
    });
    runs.listRunQcMetrics.mockResolvedValue({ ...noMatrices, metrics: [
      { ...measurement, sample_id: 'S1 ', source_artifact_ids: ['counts'] },
    ] });
    renderWithProviders(<HandoffWorkbench run={run} />);
    await user.click(await screen.findByLabelText('Select file counts'));
    await user.type(screen.getByLabelText('Search result files'), 'other');
    await user.click(screen.getByRole('button', { name: 'Sample files' }));
    expect(screen.getByLabelText('Select file spaced')).not.toBeChecked();
    expect(screen.queryAllByLabelText(/^Select file /)).toHaveLength(1);
    await user.click(screen.getByRole('button', { name: 'Metric source' }));
    expect(screen.getByLabelText('Select file counts')).toBeChecked();
    expect(screen.queryAllByLabelText(/^Select file /)).toHaveLength(1);
    await user.click(screen.getByRole('button', { name: 'Clear QC filter' }));
    expect(screen.getByLabelText('Search result files')).toHaveValue('other');
    await user.click(screen.getByRole('button', { name: 'Reset filters' }));
    expect(screen.getByLabelText('Select file counts')).toBeChecked();
    expect(runs.downloadRunArtifact).not.toHaveBeenCalled();
  });

  it('never substitutes a sample, experiment or a filename for a missing or unusable source', async () => {
    const user = userEvent.setup();
    runs.listRunArtifacts.mockResolvedValue({ generation_id: 'gen-current', next_cursor: null, artifacts: [
      signalFile, { ...file, availability: 'pruned' }, { ...file, artifact_id: 'invalid', size_bytes: -1 },
    ] });
    runs.listRunQcMetrics.mockResolvedValue({ ...noMatrices, metrics: [
      { ...measurement, source_artifact_ids: [] },
      { ...measurement, scope: 'run', source_artifact_id: 'counts' },
      { ...measurement, scope: { kind: 'experiment', id: 'S1' }, source_artifact_id: 'signal.bw' },
      { ...measurement, scope: { kind: 'sample', id: 'S10' }, source_artifact_ids: ['counts', 'bw'] },
      { ...measurement, scope: 'experiment', source_artifact_id: 'bw', source_artifact_ids: ['counts'] },
      { ...measurement, sample_id: '', source_artifact_id: 'invalid' },
    ] });
    renderWithProviders(<HandoffWorkbench run={run} />);
    const table = within(await screen.findByRole('table', { name: 'QC measurements' }));
    expect(table.getByText('Source not recorded')).toBeVisible();
    expect(table.getAllByText('Source unavailable')).toHaveLength(5);
    expect(table.queryByRole('button', { name: 'Metric source' })).not.toBeInTheDocument();
    await user.click(table.getByRole('button', { name: 'Sample files' }));
    expect(screen.getByLabelText('Select file bw')).toBeEnabled();
    expect(runs.downloadRunArtifact).not.toHaveBeenCalled();
  });

  it('waits for the source page, retries without fetching bytes, and revokes the action on denial', async () => {
    const user = userEvent.setup();
    runs.listRunQcMetrics.mockResolvedValue({ ...noMatrices, metrics: [{ ...measurement, source_artifact_id: 'counts' }] });
    runs.listRunArtifacts
      .mockResolvedValueOnce({ generation_id: 'gen-current', artifacts: [signalFile], next_cursor: 'page2' })
      .mockRejectedValueOnce(new ApiError(500, 'SERVER_ERROR', 'internal'))
      .mockResolvedValueOnce({ generation_id: 'gen-current', artifacts: [file], next_cursor: null });
    renderWithProviders(<HandoffWorkbench run={run} />);
    await user.click(await screen.findByRole('button', { name: 'Metric source' }));
    const retry = await screen.findByRole('button', { name: 'Retry file list' });
    expect(screen.queryByText(/source unavailable|source is unavailable|No matching files/i)).not.toBeInTheDocument();
    expect(screen.queryByText('signal.bw')).not.toBeInTheDocument();
    await user.click(retry);
    const original = await screen.findByRole('button', { name: 'Download counts.tsv (counts)' });
    expect(runs.listRunArtifacts).toHaveBeenLastCalledWith('run-1', { generation_id: 'gen-current', cursor: 'page2' }, expect.anything());
    expect(runs.downloadRunArtifact).not.toHaveBeenCalled();
    runs.downloadRunArtifact.mockRejectedValueOnce(new ApiError(403, 'FORBIDDEN', 'denied'));
    await user.click(original);
    expect(runs.downloadRunArtifact).toHaveBeenCalledWith('run-1', 'counts', { generation_id: 'gen-current' }, expect.anything());
    expect(await screen.findByText('Source unavailable')).toBeVisible();
    expect(screen.queryByRole('button', { name: 'Metric source' })).not.toBeInTheDocument();
    expect(artifactDownload.saveArtifactBlob).not.toHaveBeenCalled();
  });

  it('keeps focus on the original QC row when the last page arrives after Back to QC', async () => {
    const user = userEvent.setup();
    runs.listRunQcMetrics.mockResolvedValue({ ...noMatrices, metrics: [measurement] });
    let complete!: (value: unknown) => void;
    runs.listRunArtifacts.mockResolvedValueOnce({ generation_id: 'gen-current', artifacts: [file], next_cursor: 'more' })
      .mockReturnValueOnce(new Promise(resolve => { complete = resolve; }));
    renderWithProviders(<HandoffWorkbench run={run} />);
    const button = await screen.findByRole('button', { name: 'Sample files' });
    await user.click(button);
    await user.click(screen.getByRole('button', { name: 'Back to QC' }));
    expect(button).toHaveFocus();
    await act(async () => complete({ generation_id: 'gen-current', artifacts: [signalFile], next_cursor: null }));
    expect(await screen.findByRole('heading', { name: 'signal.bw' })).toBeVisible();
    expect(button).toHaveFocus();
  });

  it('drops a pending sample lookup when the selected generation changes, including reused file IDs', async () => {
    const user = userEvent.setup();
    const old = { ...generations[1], state: 'retained' };
    runs.listRunGenerations.mockResolvedValue({ run_id: run.run_id, current_generation_id: 'gen-current', generations: [generations[0], old] });
    runs.listRunQcMetrics.mockResolvedValueOnce({ ...noMatrices, metrics: [measurement] })
      .mockResolvedValueOnce({ ...noMatrices, generation_id: old.generation_id, metrics: [] });
    runs.getRunGenerationHandoff.mockResolvedValueOnce(pinned).mockResolvedValueOnce({ ...pinned, ...old });
    viewer.getRunBrowserSession.mockResolvedValueOnce({ ...session, tracks: [] })
      .mockResolvedValueOnce({ ...session, generation_id: old.generation_id, tracks: [] });
    let complete!: (value: unknown) => void;
    runs.listRunArtifacts.mockResolvedValueOnce({ generation_id: 'gen-current', artifacts: [file], next_cursor: 'more' })
      .mockReturnValueOnce(new Promise(resolve => { complete = resolve; }))
      .mockResolvedValueOnce({ generation_id: old.generation_id, next_cursor: null,
        artifacts: [{ ...signalFile, filename: 'old.bw', generation_id: old.generation_id }] });
    renderWithProviders(<HandoffWorkbench run={run} />);
    await user.click(await screen.findByRole('button', { name: 'Sample files' }));
    expect(await screen.findByText('Loading file list…')).toBeVisible();
    expect(screen.queryByText(/No files are listed/)).not.toBeInTheDocument();
    await user.selectOptions(screen.getByLabelText('Result version'), old.generation_id);
    expect(await screen.findByRole('heading', { name: 'old.bw' })).toBeVisible();
    expect(runs.listRunArtifacts.mock.calls[1][2].signal.aborted).toBe(true);
    await act(async () => complete({ generation_id: 'gen-current', artifacts: [signalFile], next_cursor: null }));
    expect(screen.queryByText('Clear QC filter')).not.toBeInTheDocument();
    expect(screen.queryByRole('heading', { name: 'signal.bw' })).not.toBeInTheDocument();
    expect(screen.getByLabelText('Select file bw')).not.toBeChecked();
  });

  it('stops an in-flight file and the all-BigWig ZIP if a later page reports a reclaimed member', async () => {
    const user = userEvent.setup();
    const zip = vi.spyOn(resultZip, 'downloadResultZip').mockResolvedValue('sent');
    let resolve!: (blob: Blob) => void;
    runs.downloadRunArtifact.mockReturnValueOnce(new Promise<Blob>((done) => { resolve = done; }));
    runs.getRunGenerationHandoff.mockResolvedValue({ ...pinned, handoffs: [{ ...delivery, member_artifact_ids: ['bw'] }] });
    runs.listRunArtifacts
      .mockResolvedValueOnce({ generation_id: 'gen-current', artifacts: [signalFile], next_cursor: 'page2' })
      .mockResolvedValueOnce({ generation_id: 'gen-current', artifacts: [file], next_cursor: null, pruned_artifact_ids: ['bw'] });
    renderWithProviders(<HandoffWorkbench run={run} />);
    await user.click(await screen.findByRole('button', { name: 'Download signal.bw (bw)' }));
    const signal = runs.downloadRunArtifact.mock.calls[0][3].signal;
    expect(screen.getByText('Ready for handoff')).toBeVisible();
    expect(screen.getByLabelText(commandLabel)).toHaveValue(currentCommand);
    await user.click(screen.getByRole('button', { name: 'Download all BigWig' }));
    expect(await screen.findByText('Unavailable · File reclaimed.')).toBeVisible();
    expect(screen.queryByLabelText(commandLabel)).not.toBeInTheDocument();
    expect(signal.aborted).toBe(true);
    await act(async () => { resolve(data); });
    expect(artifactDownload.saveArtifactBlob).not.toHaveBeenCalled();
    expect(zip).not.toHaveBeenCalled();
    expect(screen.queryByText('Ready for handoff')).not.toBeInTheDocument();
    expect(screen.getByRole('button', { name: /Download all BigWig/ })).toBeDisabled();
    expect(screen.getByRole('checkbox', { name: 'Select file bw' })).toBeDisabled();
    await user.click(screen.getByRole('checkbox', { name: 'Select matching files' }));
    await user.click(screen.getByRole('button', { name: 'Download selected ZIP' }));
    expect(zip).toHaveBeenCalledTimes(1);
    expect(zip.mock.calls[0][0].files.map((item) => item.artifact.artifact_id)).toEqual(['counts']);
  });

  it.each(['late', 'same turn'])('discards a single response after the ZIP reports that member unavailable (%s)', async (timing) => {
    const user = userEvent.setup();
    runs.listRunArtifacts.mockResolvedValue({ generation_id: 'gen-current', artifacts: [file, signalFile], next_cursor: null });
    let finish!: (blob: Blob) => void;
    runs.downloadRunArtifact.mockReturnValueOnce(new Promise<Blob>((resolve) => { finish = resolve; }));
    let fail!: (error: Error) => void;
    vi.spyOn(resultZip, 'downloadResultZip').mockReturnValueOnce(new Promise((_, reject) => { fail = reject; }));
    renderWithProviders(<HandoffWorkbench run={run} />);
    await user.click(await screen.findByRole('button', { name: 'Download signal.bw (bw)' }));
    const signal = runs.downloadRunArtifact.mock.calls[0][3].signal;
    await user.click(screen.getByRole('button', { name: /Download all BigWig/ }));
    await act(async () => {
      fail(new resultZip.ResultZipError('Unavailable', 'bw'));
      if (timing === 'same turn') finish(data);
    });
    expect(await screen.findByText(/ZIP stopped/)).toBeVisible();
    expect(screen.queryByLabelText(commandLabel)).not.toBeInTheDocument();
    expect(signal.aborted).toBe(true);
    expect(screen.queryByText('Requesting…')).not.toBeInTheDocument();
    expect(screen.getByRole('button', { name: 'Download signal.bw (bw)' })).toBeDisabled();
    if (timing === 'late') await act(async () => { finish(data); });
    expect(artifactDownload.saveArtifactBlob).not.toHaveBeenCalled();
    await user.click(screen.getByRole('button', { name: 'Download counts.tsv (counts)' }));
    expect(artifactDownload.saveArtifactBlob).toHaveBeenCalledWith(data, 'counts.tsv');
  });

  it('aborts only ZIPs containing a file reclaimed during a parallel single download', async () => {
    const user = userEvent.setup();
    const zip = vi.spyOn(resultZip, 'downloadResultZip').mockImplementation(({ signal }) =>
      new Promise((_, reject) => signal.addEventListener('abort', () => reject(signal.reason))));
    runs.listRunArtifacts.mockResolvedValue({ generation_id: 'gen-current', artifacts: [file, signalFile], next_cursor: null });
    runs.downloadRunArtifact.mockRejectedValue(new ApiError(410, 'ARTIFACT_PRUNED', 'gone'));
    renderWithProviders(<HandoffWorkbench run={run} />);
    await user.click(await screen.findByRole('checkbox', { name: 'Select file bw' }));
    await user.click(screen.getByRole('button', { name: 'Download selected ZIP' }));
    await user.click(screen.getByRole('checkbox', { name: 'Select file bw' }));
    await user.click(screen.getByRole('button', { name: 'Download counts.tsv (counts)' }));
    expect(await screen.findByText('Unavailable · File reclaimed.')).toBeVisible();
    expect(zip.mock.calls[0][0].signal.aborted).toBe(false);
    await user.click(screen.getByRole('button', { name: 'Download signal.bw (bw)' }));
    expect(zip.mock.calls[0][0].signal.aborted).toBe(true);
    expect(await screen.findByText(/ZIP stopped/)).toHaveTextContent('samples/S1/signal.bw');
    expect(screen.queryByRole('button', { name: 'Retry same ZIP' })).not.toBeInTheDocument();
    expect(screen.queryByText(/ZIP sent/)).not.toBeInTheDocument();
  });

  it('stops requesting inventory pages after cancelling a pending all-BigWig download', async () => {
    const user = userEvent.setup();
    const zip = vi.spyOn(resultZip, 'downloadResultZip').mockResolvedValue('sent');
    const page = { generation_id: 'gen-current', artifacts: [file], next_cursor: 'page3' };
    let finish!: (value: typeof page) => void;
    runs.listRunArtifacts
      .mockResolvedValueOnce({ generation_id: 'gen-current', artifacts: [signalFile], next_cursor: 'page2' })
      .mockReturnValueOnce(new Promise<typeof page>((resolve) => { finish = resolve; }))
      .mockResolvedValueOnce({ generation_id: 'gen-current', artifacts: [], next_cursor: null });
    renderWithProviders(<HandoffWorkbench run={run} />);
    await user.click(await screen.findByRole('button', { name: 'Download all BigWig' }));
    expect(runs.listRunArtifacts).toHaveBeenCalledTimes(2);
    await user.click(screen.getByRole('button', { name: 'Cancel BigWig download' }));
    await act(async () => { finish(page); });
    expect(await screen.findByText('2 files listed so far')).toBeVisible();
    expect(screen.getByRole('button', { name: 'Load more files' })).toBeEnabled();
    expect(runs.listRunArtifacts).toHaveBeenCalledTimes(2);
    expect(zip).not.toHaveBeenCalled();
  });

  it('pauses a paged all-BigWig request on a transient error, then resumes once without losing an individual request', async () => {
    const user = userEvent.setup();
    const zip = vi.spyOn(resultZip, 'downloadResultZip').mockResolvedValue('sent');
    let resolve!: (blob: Blob) => void;
    runs.downloadRunArtifact.mockReturnValueOnce(new Promise<Blob>((done) => { resolve = done; }));
    runs.listRunArtifacts
      .mockResolvedValueOnce({ generation_id: 'gen-current', artifacts: [file], next_cursor: 'page2' })
      .mockRejectedValueOnce(new ApiError(500, 'SERVER_ERROR', 'internal'))
      .mockResolvedValueOnce({ generation_id: 'gen-current', artifacts: [signalFile], next_cursor: null });
    renderWithProviders(<HandoffWorkbench run={run} />);
    await user.click(await screen.findByRole('button', { name: 'Download counts.tsv (counts)' }));
    const signal = runs.downloadRunArtifact.mock.calls[0][3].signal;
    await user.click(screen.getByRole('button', { name: 'Download all BigWig' }));
    const retry = await screen.findByRole('button', { name: 'Retry file list' });
    expect(runs.listRunArtifacts).toHaveBeenCalledTimes(2);
    expect(zip).not.toHaveBeenCalled();
    expect(signal.aborted).toBe(false);
    await user.click(retry);
    expect(await screen.findByText(/ZIP sent to browser/)).toBeVisible();
    expect(zip).toHaveBeenCalledTimes(1);
    expect(zip.mock.calls[0][0].files.map((item) => item.artifact.artifact_id)).toEqual(['bw']);
    await user.type(screen.getByLabelText('Search result files'), 'S1');
    expect(screen.queryByText('counts.tsv')).not.toBeInTheDocument();
    expect(signal.aborted).toBe(false);
    await act(async () => { resolve(data); });
    expect(artifactDownload.saveArtifactBlob).toHaveBeenCalledWith(data, 'counts.tsv');
    await user.click(screen.getByRole('button', { name: 'Reset filters' }));
    expect(screen.getByText('Sent to browser')).toBeVisible();
  });

  it.each([
    { generation_id: 'gen-old' }, { artifacts: [signalFile] }, { next_cursor: 'page2' },
  ])('stops a requested ZIP before reading any bytes on an inconsistent continuation (%#)', async (overrides) => {
    const user = userEvent.setup();
    const zip = vi.spyOn(resultZip, 'downloadResultZip').mockResolvedValue('sent');
    runs.listRunArtifacts
      .mockResolvedValueOnce({ generation_id: 'gen-current', artifacts: [signalFile], next_cursor: 'page2' })
      .mockResolvedValueOnce({ generation_id: 'gen-current', artifacts: [file], next_cursor: null, ...overrides });
    renderWithProviders(<HandoffWorkbench run={run} />);
    await user.click(await screen.findByRole('button', { name: 'Download all BigWig' }));
    expect(await screen.findByRole('alert')).toBeVisible();
    expect(zip).not.toHaveBeenCalled();
    expect(screen.queryByRole('button', { name: 'Retry file list' })).not.toBeInTheDocument();
    expect(runs.listRunArtifacts).toHaveBeenCalledTimes(2);
  });

  const reconnect = async () => {
    await act(async () => {
      window.dispatchEvent(new Event('offline'));
      window.dispatchEvent(new Event('online'));
    });
  };

  const refreshResults = async (expectedReads = 2) => {
    let release!: (handoff: typeof pinned) => void;
    runs.getRunGenerationHandoff.mockReturnValueOnce(new Promise(resolve => { release = resolve; }));
    await reconnect();
    expect(await screen.findByText('Loading result files…')).toBeVisible();
    expect(runs.getRunGenerationHandoff).toHaveBeenCalledTimes(expectedReads);
    expect(runs.listRunArtifacts).toHaveBeenCalledTimes(expectedReads);
    expect(screen.queryByRole('button', { name: /Download|Retry same ZIP/ })).not.toBeInTheDocument();
    await act(async () => { release(pinned); });
    await screen.findByRole('region', { name: 'Result files' });
  };

  it.each(['original', 'replacement'])('reveals an interrupted single-file ZIP only for the rechecked original (%s)', async member => {
    const zip = vi.spyOn(resultZip, 'downloadResultZip').mockImplementationOnce(({ signal }) =>
      new Promise((_, reject) => signal.addEventListener('abort', () => reject(signal.reason))),
    ).mockResolvedValue('sent');
    const { user } = await load();
    const details = () => screen.getByText('File details');
    expect(details().closest('details')).not.toHaveAttribute('open');
    await user.click(details());
    await user.click(screen.getByRole('button', { name: 'Download ZIP with manifest' }));
    const picker = screen.getByLabelText('Result version');
    picker.focus();
    if (member === 'replacement') {
      runs.listRunArtifacts.mockResolvedValue({ generation_id: file.generation_id, artifacts: [{ ...file, artifact_id: 'other' }] });
    }
    await refreshResults();
    expect(picker).toHaveFocus();
    expect(zip.mock.calls[0][0].signal.aborted).toBe(true);
    expect(zip).toHaveBeenCalledTimes(1);
    expect(screen.getByRole('button', { name: 'Download counts.tsv' })).toBeEnabled();
    if (member === 'replacement') {
      expect(details().closest('details')).not.toHaveAttribute('open');
      expect(screen.queryAllByText(/ZIP cancelled|Original ZIP|Retry same ZIP/)).toHaveLength(0);
      return;
    }
    expect(screen.getByText('ZIP cancelled.')).toBeVisible();
    const retry = screen.getByRole('button', { name: 'Retry same ZIP' });
    expect(retry).toBeVisible();
    expect(retry).toHaveAccessibleDescription('Original ZIP · run/counts.tsv');
    await user.click(retry);
    expect(zip).toHaveBeenCalledTimes(2);
    expect(zip.mock.calls[1][0].manifest).toBe(zip.mock.calls[0][0].manifest);
    expect(screen.getByText(/ZIP sent to browser/)).toBeVisible();
    expect(runs.downloadRunArtifact).not.toHaveBeenCalled();
  });

  it('shows a pending single-file save once and respects a manual collapse when it settles', async () => {
    const close = hold('saved' as const);
    const zip = vi.spyOn(resultZip, 'downloadResultZip').mockImplementationOnce(({ onProgress }) => {
      onProgress({ filesDone: 1, bytesDone: file.size_bytes });
      return close.response;
    });
    const { user } = await load();
    await user.click(screen.getByText('File details'));
    await user.click(screen.getByRole('button', { name: 'Download ZIP with manifest' }));
    await refreshResults();
    expect(screen.getByText('Finalizing ZIP…')).toBeVisible();
    expect(screen.getByRole('button', { name: 'Download ZIP with manifest' })).toBeDisabled();
    expect(screen.queryByText('Retry same ZIP')).not.toBeInTheDocument();
    await user.click(screen.getByText('File details'));
    await close.release();
    expect(screen.getByText('ZIP saved to disk.')).not.toBeVisible();
    expect(zip).toHaveBeenCalledTimes(1);
  });

  it.each([false, true])('keeps the original ZIP separate from a new selection with the same filename (reconnect %s)', async (refresh) => {
    const user = userEvent.setup();
    const zip = vi.spyOn(resultZip, 'downloadResultZip')
      .mockRejectedValueOnce(new resultZip.ResultZipError('Download interrupted.'))
      .mockResolvedValue('sent');
    const second = { ...signalFile, artifact_id: 'bw2', scope: { kind: 'sample', id: 'S2' } };
    runs.listRunArtifacts.mockResolvedValue({ generation_id: 'gen-current', artifacts: [signalFile, second], next_cursor: null });
    renderWithProviders(<HandoffWorkbench run={run} />);
    await user.click(await screen.findByRole('checkbox', { name: 'Select file bw' }));
    const download = () => screen.getByRole('button', { name: 'Download selected ZIP' });
    await user.click(download());
    await user.click(screen.getByRole('button', { name: 'Clear selection' }));
    await user.click(screen.getByRole('checkbox', { name: 'Select file bw2' }));
    if (refresh) {
      await refreshResults();
      expect(zip).toHaveBeenCalledTimes(1);
      expect(runs.downloadRunArtifact).not.toHaveBeenCalled();
    }
    expect(screen.getByLabelText('Select file bw')).not.toBeChecked();
    expect(screen.getByLabelText('Select file bw2')).toBeChecked();
    const retry = screen.getByRole('button', { name: 'Retry same ZIP' });
    expect(retry).toHaveAccessibleDescription('Original ZIP · samples/S1/signal.bw');
    await user.click(retry);
    expect(screen.queryByText(/Original ZIP/)).not.toBeInTheDocument();
    await user.click(download());
    expect(zip.mock.calls.map(([plan]) => plan.files.map(({ artifact }) => artifact.artifact_id))).toEqual([['bw'], ['bw'], ['bw2']]);
    expect(zip.mock.calls[1][0].manifest).toBe(zip.mock.calls[0][0].manifest);
    expect(JSON.parse(zip.mock.calls[1][0].manifest).files).toMatchObject([
      { artifact_id: 'bw', sample_id: 'S1', path: 'samples/S1/signal.bw' },
    ]);
    expect(JSON.parse(zip.mock.calls[2][0].manifest)).toMatchObject({
      run_id: 'run-1', generation_id: 'gen-current', files: [{ artifact_id: 'bw2', sample_id: 'S2', path: 'samples/S2/signal.bw' }],
    });
  });

  const cancelledSelection = async (view = <HandoffWorkbench run={run} />) => {
    function Results() {
      return useAuth().loading ? null : view;
    }
    const user = userEvent.setup();
    const zip = vi.spyOn(resultZip, 'downloadResultZip').mockResolvedValue('cancelled');
    const page = { generation_id: 'gen-current', artifacts: [signalFile, file], next_cursor: null };
    runs.listRunArtifacts.mockResolvedValue(page);
    renderWithProviders(<AuthProvider><Results /></AuthProvider>);
    await user.click(await screen.findByLabelText('Select matching files'));
    await user.click(screen.getByRole('button', { name: 'Download selected ZIP' }));
    expect(screen.getByRole('button', { name: 'Retry same ZIP' })).toHaveAccessibleDescription('Original ZIP · samples/S1/signal.bw · run/counts.tsv');
    return { page, zip, user };
  };

  const expectCleared = async () => {
    await waitFor(() => expect(screen.getByLabelText('Select file counts')).not.toBeChecked());
    expect(screen.queryByRole('button', { name: 'Retry same ZIP' })).not.toBeInTheDocument();
    expect(screen.getByRole('button', { name: 'Download selected ZIP' })).toBeDisabled();
  };

  it('refreshes pinned results on reconnect after a backward clock adjustment', async () => {
    const { page, zip } = await cancelledSelection();
    runs.listRunArtifacts.mockResolvedValueOnce({ ...page, pruned_artifact_ids: ['bw'] });
    const now = Date.now;
    vi.spyOn(Date, 'now').mockImplementation(() => now() - 2_000);
    await reconnect();
    await waitFor(() => expect(screen.getByLabelText('Select file bw')).toBeDisabled());
    expect(runs.listRunGenerations).toHaveBeenCalledTimes(2);
    expect(runs.getRunGenerationHandoff).toHaveBeenCalledTimes(2);
    expect(runs.listRunArtifacts).toHaveBeenCalledTimes(2);
    expect(screen.queryByRole('button', { name: 'Retry same ZIP' })).not.toBeInTheDocument();
    expect(zip).toHaveBeenCalledTimes(1);
  });

  it.each(['missing member', 'access denial'])('does not reuse either selection after %s', async change => {
    const { page, zip } = await cancelledSelection();
    if (change === 'missing member') {
      runs.listRunArtifacts.mockResolvedValue({ ...page, artifacts: [file, { ...signalFile, artifact_id: 'other' }] });
      await reconnect();
      await screen.findByLabelText('Select file other');
    } else {
      runs.listRunArtifacts.mockRejectedValueOnce(new ApiError(403, 'FORBIDDEN', 'denied'));
      await reconnect();
      expect(await screen.findByText(/Results unavailable for this generation/)).toBeVisible();
      expect(screen.queryByRole('button', { name: /Download|Retry same ZIP/ })).not.toBeInTheDocument();
      await reconnect();
    }
    await expectCleared();
    expect(zip).toHaveBeenCalledTimes(1);
  });

  it.each(['account change', 'session error', 'missing ID'])('rechecks a fresh session on reconnect after %s', async change => {
    const { zip } = await cancelledSelection();
    expect(fetchSessionState).toHaveBeenCalledTimes(1);
    let release!: () => void;
    const late = new Promise<void>(resolve => { release = resolve; });
    vi.mocked(fetchSessionState).mockImplementationOnce(async () => {
      await late;
      if (change === 'session error') throw new TypeError('Disconnected');
      const principal = { user_id: change === 'missing ID' ? '' : 'user-2', username: 'other', role: 'member' };
      return { ok: true, authenticated: true, principal, setup_required: false };
    });
    await reconnect();
    expect(fetchSessionState).toHaveBeenCalledTimes(2);
    expect(runs.getRunGenerationHandoff).toHaveBeenCalledTimes(2);
    expect(runs.listRunArtifacts).toHaveBeenCalledTimes(2);
    expect(await screen.findByText('Loading result files…')).toBeVisible();
    expect(screen.queryAllByRole('button', { name: /Download|Retry same ZIP/ })).toHaveLength(0);
    await act(async () => { release(); });
    if (change !== 'account change') {
      expect(await screen.findByText(/Could not verify your session/)).toBeVisible();
      expect(screen.queryAllByRole('button', { name: /Download|Retry same ZIP/ })).toHaveLength(0);
      await reconnect();
    }
    await expectCleared();
    expect(zip).toHaveBeenCalledTimes(1);
  });

  function hold<T>(value: T) {
    let release!: () => void;
    const gate = new Promise<void>(resolve => { release = resolve; });
    return {
      response: gate.then(() => value),
      async release() {
        await act(async () => {
          release();
          // Let the query notify React before checking which actions are visible.
          await new Promise(requestAnimationFrame);
        });
      },
    };
  }

  it.each(['same account', 'account change', 'reply while offline'])('checks the latest session on overlapping reconnects (%s)', async change => {
    const { zip } = await cancelledSelection();
    const auth = vi.mocked(fetchSessionState);
    const initial = await auth.mock.results[0].value;
    const first = hold(initial);
    const second = hold(change === 'same account' ? initial : {
      ...initial, principal: { user_id: 'user-2', username: 'other', role: 'member' },
    });
    auth.mockReturnValueOnce(first.response).mockReturnValueOnce(second.response);
    await reconnect();
    await screen.findByText('Loading result files…');
    if (change === 'reply while offline') {
      await act(async () => { window.dispatchEvent(new Event('offline')); });
      try {
        await first.release();
        expect(screen.queryAllByRole('button', { name: /Download|Retry same ZIP/ })).toHaveLength(0);
      } finally {
        await act(async () => { window.dispatchEvent(new Event('online')); });
      }
    } else {
      await reconnect();
      await first.release();
    }
    expect(auth).toHaveBeenCalledTimes(3);
    expect(screen.getByText('Loading result files…')).toBeVisible();
    expect(screen.queryAllByRole('button', { name: /Download|Retry same ZIP/ })).toHaveLength(0);
    await second.release();
    if (change !== 'same account') await expectCleared();
    else {
      expect(await screen.findByLabelText('Select matching files')).toBeChecked();
      expect(screen.getByRole('button', { name: 'Retry same ZIP' })).toBeEnabled();
    }
    expect(zip).toHaveBeenCalledTimes(1);
  });

  it.each(['handoff', 'file list'])('uses the latest %s on overlapping reconnects even if the old reply arrives last', async source => {
    const { page, zip, user } = await cancelledSelection();
    await user.click(screen.getByLabelText('Select file bw'));
    const old = hold(source === 'handoff' ? pinned : page);
    const read = source === 'handoff' ? runs.getRunGenerationHandoff : runs.listRunArtifacts;
    read.mockReturnValueOnce(old.response);
    await reconnect();
    await screen.findByText('Loading result files…');
    read.mockResolvedValueOnce({ ...(source === 'handoff' ? pinned : page), pruned_artifact_ids: ['bw'] });
    await reconnect();
    expect(runs.getRunGenerationHandoff).toHaveBeenCalledTimes(3);
    expect(runs.listRunArtifacts).toHaveBeenCalledTimes(3);
    expect(await screen.findByLabelText('Select file bw')).toBeDisabled();
    await old.release();
    expect(screen.getByLabelText('Select file bw')).toBeDisabled();
    expect(screen.queryByRole('button', { name: 'Retry same ZIP' })).not.toBeInTheDocument();
    expect(screen.getByLabelText('Select file counts')).toBeChecked();
    expect(zip).toHaveBeenCalledTimes(1);
    await user.click(screen.getByRole('button', { name: 'Download selected ZIP' }));
    expect(zip.mock.calls[1][0].files.map(entry => entry.artifact.artifact_id)).toEqual(['counts']);
  });

  it.each(['denial', 'interruption'])('waits for a paused run retry and drops choices on denial (%s)', async cause => {
    const readRun = vi.fn().mockResolvedValue({ run });
    function RunDetail() {
      const detail = useQuery({ queryKey: ['run', run.run_id], queryFn: readRun, retry: 1, retryDelay: 0 });
      return <>{detail.isPaused && <p>Run check paused</p>}<HandoffWorkbench run={run} /></>;
    }
    const { zip } = await cancelledSelection(<RunDetail />);
    let fail!: (error: Error) => void;
    readRun.mockReturnValueOnce(new Promise((_, reject) => { fail = reject; }));
    await reconnect();
    expect(await screen.findByText('Loading result files…')).toBeVisible();
    try {
      await act(async () => {
        window.dispatchEvent(new Event('offline'));
        fail(cause === 'denial' ? new ApiError(403, 'FORBIDDEN', 'denied') : new TypeError('Disconnected'));
      });
      expect(await screen.findByText('Run check paused')).toBeVisible();
      expect(readRun).toHaveBeenCalledTimes(2);
      expect(screen.queryAllByRole('button', { name: /Download|Retry same ZIP/ })).toHaveLength(0);
    } finally {
      await act(async () => { window.dispatchEvent(new Event('online')); });
    }
    if (cause === 'denial') await expectCleared();
    else {
      expect(await screen.findByLabelText('Select file counts')).toBeChecked();
      expect(screen.getByRole('button', { name: 'Retry same ZIP' })).toBeEnabled();
    }
    expect(readRun).toHaveBeenCalledTimes(3);
    expect(zip).toHaveBeenCalledTimes(1);
  });

  const startFinalizingZip = async (fails = false) => {
    const user = userEvent.setup();
    const close = hold('saved' as const);
    const zip = vi.spyOn(resultZip, 'downloadResultZip').mockImplementationOnce(async ({ onProgress, signal }) => {
      onProgress({ filesDone: 1, bytesDone: signalFile.size_bytes });
      // An output.close() already in progress can succeed even after abort.
      const state = await close.response;
      if (fails) throw signal.reason;
      return state;
    }).mockResolvedValue('sent');
    const page = { generation_id: 'gen-current', artifacts: [signalFile, file], next_cursor: null };
    runs.listRunArtifacts.mockResolvedValue(page);
    renderWithProviders(<HandoffWorkbench run={run} />);
    const download = () => screen.getByRole('button', { name: 'Download selected ZIP' });
    await user.click(await screen.findByLabelText('Select file bw'));
    await user.click(download());
    expect(screen.getByText('Finalizing ZIP…')).toBeVisible();
    await user.click(screen.getByLabelText('Select file bw'));
    await user.click(screen.getByLabelText('Select file counts'));
    return { user, close, zip, page, download };
  };

  it.each(['before', 'during', 'after'])('never offers a saved ZIP for retry when close succeeds %s the recheck', async timing => {
    const { user, close, zip, page, download } = await startFinalizingZip();
    if (timing === 'before') {
      await close.release();
      expect(screen.getByText('ZIP saved to disk.')).toBeVisible();
    }
    const inventory = hold(page);
    runs.listRunArtifacts.mockReturnValueOnce(inventory.response);
    await reconnect();
    await screen.findByText('Loading result files…');
    expect(screen.queryByRole('button', { name: /Download|Retry same ZIP/ })).not.toBeInTheDocument();
    if (timing === 'during') await close.release();
    await inventory.release();
    expect(await screen.findByLabelText('Select file counts')).toBeChecked();
    expect(screen.getByLabelText('Select file bw')).not.toBeChecked();
    expect(screen.queryAllByText(/ZIP cancelled|Retry same ZIP|Original ZIP/)).toHaveLength(0);
    if (timing === 'after') {
      expect(screen.getByText('Finalizing ZIP…')).toBeVisible();
      expect(download()).toBeDisabled();
      expect(screen.queryByText(/ZIP saved|ZIP sent/)).not.toBeInTheDocument();
      await close.release();
    }
    if (timing !== 'before') expect(await screen.findByText('ZIP saved to disk.')).toBeVisible();
    expect(download()).toBeEnabled();
    expect(screen.queryAllByText(/ZIP cancelled|Retry same ZIP|Original ZIP|Finalizing ZIP/)).toHaveLength(0);
    expect(zip).toHaveBeenCalledTimes(1);
    await user.click(download());
    expect(zip.mock.calls[1][0].files.map(entry => entry.artifact.artifact_id)).toEqual(['counts']);
  });

  it.each([false, true])('only retries a failed close if the original files are still available (pruned %s)', async pruned => {
    const { user, close, zip, page, download } = await startFinalizingZip(true);
    if (pruned) runs.listRunArtifacts.mockResolvedValue({ ...page, pruned_artifact_ids: ['bw'] });
    await refreshResults();
    expect(zip.mock.calls[0][0].signal.aborted).toBe(true);
    expect(screen.queryAllByText(/ZIP cancelled|Retry same ZIP|ZIP saved|ZIP sent/)).toHaveLength(0);
    await close.release();
    expect(zip).toHaveBeenCalledTimes(1);
    expect(download()).toBeEnabled();
    expect(screen.queryByText(/ZIP saved|ZIP sent/)).not.toBeInTheDocument();
    if (pruned) {
      expect(screen.getByLabelText('Select file bw')).toBeDisabled();
      expect(screen.queryAllByText(/Retry same ZIP|Original ZIP/)).toHaveLength(0);
      return;
    }
    expect(screen.getByText('Could not create the ZIP. Try again.')).toHaveAttribute('role', 'alert');
    const retry = screen.getByRole('button', { name: 'Retry same ZIP' });
    expect(retry).toHaveAccessibleDescription('Original ZIP · samples/S1/signal.bw');
    await user.click(retry);
    expect(zip.mock.calls[1][0].manifest).toBe(zip.mock.calls[0][0].manifest);
    expect(screen.getByLabelText('Select file counts')).toBeChecked();
  });

  it.each(['generation change', 'reconnect'])('cancels, retries the original list after edits, and aborts the retry on %s', async change => {
    const user = userEvent.setup();
    const zip = vi.spyOn(resultZip, 'downloadResultZip').mockImplementation(({ signal, onProgress }) => {
      onProgress({ filesDone: 0, bytesDone: 5 });
      return new Promise((_, reject) => signal.addEventListener('abort', () => reject(signal.reason)));
    });
    runs.listRunArtifacts.mockResolvedValue({ generation_id: 'gen-current', artifacts: [file, signalFile], next_cursor: null });
    renderWithProviders(<HandoffWorkbench run={run} />);
    await user.click(await screen.findByRole('checkbox', { name: 'Select file bw' }));
    await user.click(screen.getByRole('button', { name: 'Download selected ZIP' }));
    expect(screen.getByRole('progressbar', { name: 'ZIP progress' })).toHaveProperty('value', 5);
    expect(screen.getByRole('button', { name: /Download all BigWig/ })).toBeDisabled();
    await user.click(screen.getByRole('button', { name: 'Cancel ZIP' }));
    expect(zip.mock.calls[0][0].signal.aborted).toBe(true);
    await user.click(screen.getByRole('checkbox', { name: 'Select matching files' }));
    if (change === 'generation change') {
      await refreshResults();
      expect(zip).toHaveBeenCalledTimes(1);
      expect(screen.getByLabelText('Select matching files')).toBeChecked();
    }
    await user.click(screen.getByRole('button', { name: 'Retry same ZIP' }));
    expect(screen.getByRole('progressbar', { name: 'ZIP progress' })).toHaveProperty('value', 5);
    expect(zip.mock.calls[1][0].manifest).toBe(zip.mock.calls[0][0].manifest);
    expect(zip.mock.calls[1][0].files.map((item) => item.artifact.artifact_id)).toEqual(['bw']);
    if (change === 'generation change') {
      runs.getRunGenerationHandoff.mockRejectedValueOnce(new ApiError(410, 'GENERATION_RECLAIMED', 'Gone.'));
      const picker = screen.getByLabelText('Result version');
      await user.selectOptions(picker, 'gen-old');
      expect(await screen.findByText('Tombstone for gen-old')).toBeVisible();
      expect(screen.queryByRole('button', { name: /Download|Retry same ZIP/ })).not.toBeInTheDocument();
      await user.selectOptions(picker, 'gen-current');
      await expectCleared();
    } else {
      await refreshResults();
      expect(screen.getByLabelText('Select matching files')).toBeChecked();
      expect(screen.queryByRole('progressbar', { name: 'ZIP progress' })).not.toBeInTheDocument();
    }
    expect(zip.mock.calls[1][0].signal.aborted).toBe(true);
    expect(zip).toHaveBeenCalledTimes(2);
    expect(screen.queryByText(/ZIP sent|ZIP saved/)).not.toBeInTheDocument();
    if (change === 'generation change') return;

    const retry = screen.getByRole('button', { name: 'Retry same ZIP' });
    expect(retry).toHaveAccessibleDescription('Original ZIP · samples/S1/signal.bw');
    zip.mockResolvedValue('sent');
    await user.click(retry);
    expect(zip).toHaveBeenCalledTimes(3);
    expect(zip.mock.calls[2][0].manifest).toBe(zip.mock.calls[0][0].manifest);
    expect(JSON.parse(zip.mock.calls[2][0].manifest)).toMatchObject({
      run_id: 'run-1', generation_id: 'gen-current', files: [{ artifact_id: 'bw', sample_id: 'S1', path: 'samples/S1/signal.bw' }],
    });
    expect(screen.getByText(/ZIP sent to browser/)).toBeVisible();
    await refreshResults(3);
    expect(screen.queryByRole('button', { name: 'Retry same ZIP' })).not.toBeInTheDocument();
    expect(zip).toHaveBeenCalledTimes(3);
    await user.click(screen.getByRole('button', { name: 'Download selected ZIP' }));
    expect(zip.mock.calls.map(([plan]) => plan.files.map(({ artifact }) => artifact.artifact_id)))
      .toEqual([['bw'], ['bw'], ['bw'], ['counts', 'bw']]);
    expect(JSON.parse(zip.mock.calls[3][0].manifest).files).toMatchObject([
      { artifact_id: 'counts', path: 'run/counts.tsv' },
      { artifact_id: 'bw', sample_id: 'S1', path: 'samples/S1/signal.bw' },
    ]);
  });

  it('names an unavailable hidden file and keeps the other selection usable without silently skipping it', async () => {
    const user = userEvent.setup();
    const zip = vi.spyOn(resultZip, 'downloadResultZip')
      .mockRejectedValueOnce(new resultZip.ResultZipError('Unavailable', 'bw'))
      .mockResolvedValue('sent');
    runs.listRunArtifacts.mockResolvedValue({ generation_id: 'gen-current', artifacts: [file, signalFile], next_cursor: null });
    renderWithProviders(<HandoffWorkbench run={run} />);
    await user.click(await screen.findByRole('checkbox', { name: 'Select matching files' }));
    await user.type(screen.getByLabelText('Search result files'), 'counts');
    await user.click(screen.getByRole('button', { name: /Download all BigWig/ }));
    expect(await screen.findByRole('alert')).toHaveTextContent('samples/S1/signal.bw');
    const send = screen.getByRole('button', { name: 'Download selected ZIP' });
    expect(send).toBeDisabled();
    expect(screen.getByRole('button', { name: /Download all BigWig/ })).toBeDisabled();
    await user.click(screen.getByRole('button', { name: 'Remove unavailable' }));
    await user.click(send);
    expect(zip.mock.calls[1][0].files.map((item) => item.artifact.artifact_id)).toEqual(['counts']);
  });

  it('selects the full inventory beyond the visible groups without mounting collapsed rows', async () => {
    const user = userEvent.setup();
    const zip = vi.spyOn(resultZip, 'downloadResultZip').mockResolvedValue('sent');
    const artifacts = Array.from({ length: 96 }, (_, i) => ({
      ...signalFile, scope: { kind: 'sample', id: 'S' + i }, artifact_id: 'signal-' + i,
    }));
    runs.listRunArtifacts.mockResolvedValue({ generation_id: 'gen-current', artifacts, next_cursor: null });
    renderWithProviders(<HandoffWorkbench run={run} />);
    await user.click(await screen.findByRole('checkbox', { name: 'Select matching files' }));
    expect(screen.queryByText('File details')).not.toBeInTheDocument();
    expect(screen.queryByText('Sample · S95')).not.toBeInTheDocument();
    await user.click(screen.getByRole('button', { name: 'Download selected ZIP' }));
    expect(zip.mock.calls[0][0].files).toHaveLength(96);
    await user.type(screen.getByLabelText('Search result files'), 'S95');
    expect(screen.getByRole('checkbox', { name: 'Select Sample · S95' })).toBeChecked();
  });

  it.each(['../priv.tsv', '', '    ', 'priv\u202E.tsv', undefined])('uses a safe fallback name for %j in the action and the browser', async (filename) => {
    const user = userEvent.setup();
    runs.listRunArtifacts.mockResolvedValue({ generation_id: 'gen-current', artifacts: [{ ...file, filename }], next_cursor: null });
    renderWithProviders(<HandoffWorkbench run={run} />);
    await user.click(await screen.findByRole('button', { name: 'Download counts.download (counts)' }));
    expect(artifactDownload.saveArtifactBlob).toHaveBeenCalledWith(data, 'counts.download');
    expect(screen.queryByText(/priv.tsv/)).not.toBeInTheDocument();
  });

  it('distinguishes a listed file named bundle.json from the canonical manifest', async () => {
    const user = userEvent.setup();
    runs.listRunArtifacts.mockResolvedValue({ generation_id: 'gen-current', artifacts: [{ ...file, filename: 'bundle.json' }], next_cursor: null });
    renderWithProviders(<HandoffWorkbench run={run} />);
    await user.click(await screen.findByRole('button', { name: 'Download result file bundle.json (counts)' }));
    expect(artifactDownload.saveArtifactBlob).toHaveBeenCalledWith(data, 'bundle.json');
    expect(canonicalVerify.downloadCanonicalBytes).not.toHaveBeenCalled();
    expect(screen.getByRole('button', { name: 'Download bundle.json' })).toBeEnabled();
  });

  it.each([
    { run_id: 'other-run' }, { attempt_id: 'other-attempt' }, { manifest_sha256: 'other-digest' },
    { artifacts: [{ ...file, generation_id: 'other-generation' }] },
    { artifacts: [file, file] }, { artifacts: [{ ...file, artifact_id: '../other' }] },
  ])('rejects an inconsistent or ambiguous inventory (%#)', async (overrides) => {
    runs.listRunArtifacts.mockResolvedValue({ generation_id: 'gen-current', artifacts: [file], next_cursor: null, ...overrides });
    renderWithProviders(<HandoffWorkbench run={run} />);
    expect(await screen.findByRole('alert')).toBeVisible();
    expect(screen.queryByRole('button', { name: /Download/ })).not.toBeInTheDocument();
  });

  it.each([401, 403, 404, 410])('treats HTTP %s as unavailable without reporting success', async (status) => {
    runs.downloadRunArtifact.mockRejectedValueOnce(new ApiError(status, 'ERROR', 'Internal details'));
    const { user, download } = await load();
    await user.click(download);
    expect(await screen.findByRole('alert')).toHaveTextContent('Unavailable');
    expect(screen.queryByLabelText(commandLabel)).not.toBeInTheDocument();
    expect(download).toBeDisabled();
    expect(screen.queryByRole('link', { name: /downloadable/ })).not.toBeInTheDocument();
    expect(artifactDownload.saveArtifactBlob).not.toHaveBeenCalled();
    expect(screen.queryByText('Sent to browser')).not.toBeInTheDocument();
    expect(screen.queryByText('Internal details')).not.toBeInTheDocument();
    expect(screen.getByRole('button', { name: 'Download bundle.json' })).toBeEnabled();
  });

  it('does not save an incomplete file and can retry a fresh request', async () => {
    runs.downloadRunArtifact.mockResolvedValueOnce(new Blob(['incomplete']));
    const { user, download } = await load();
    await user.click(download);
    expect(await screen.findByRole('alert')).toHaveTextContent('File size differs');
    expect(artifactDownload.saveArtifactBlob).not.toHaveBeenCalled();
    await user.click(download);
    expect(artifactDownload.saveArtifactBlob).toHaveBeenCalledTimes(1);
    expect(screen.queryByRole('alert')).not.toBeInTheDocument();
  });

  it.each(['generation', 'run'])('cancels a pending download on a %s change and drops late bytes', async (change) => {
    let resolve!: (blob: Blob) => void;
    const response = new Promise<Blob>((done) => { resolve = done; });
    runs.downloadRunArtifact.mockReturnValueOnce(response);
    const { user, rendered, download } = await load();
    await user.click(download);
    expect(download).toBeDisabled();
    if (change === 'generation') {
      runs.getRunGenerationHandoff.mockRejectedValueOnce(new ApiError(410, 'GENERATION_RECLAIMED', 'Gone.'));
      await user.selectOptions(screen.getByLabelText('Result version'), 'gen-old');
      expect(await screen.findByText('Tombstone for gen-old')).toBeVisible();
    } else {
      rendered.rerender(<HandoffWorkbench run={{ ...run, run_id: 'run-2' }} />);
      expect(await screen.findByText('Generation inventory unavailable for this run.')).toBeVisible();
    }
    expect(runs.downloadRunArtifact.mock.calls[0][3].signal.aborted).toBe(true);
    await act(async () => { resolve(data); await response; });
    expect(artifactDownload.saveArtifactBlob).not.toHaveBeenCalled();
    expect(screen.queryByText('Sent to browser')).not.toBeInTheDocument();
  });

  it.each(['run_id', 'attempt_id', 'generation_id', 'manifest_sha256'])('rejects a mismatched %s on the handoff', async (field) => {
    runs.getRunGenerationHandoff.mockResolvedValue({ ...pinned, [field]: 'wrong' });
    renderWithProviders(<HandoffWorkbench run={run} />);
    expect(await screen.findByRole('alert')).toHaveTextContent('wrong generation');
    expect(screen.queryByLabelText(commandLabel)).not.toBeInTheDocument();
    expect(screen.queryByRole('button', { name: /Download/ })).not.toBeInTheDocument();
  });

  it('shows missing measurements and unknown membership without converting them to zero or claiming readiness', async () => {
    runs.listRunQcMetrics.mockResolvedValue({
      generation_id: 'gen-current', matrix_columns: ['S01'], ready_handoff: true,
      metrics: [
        { sample_id: 'S01', membership: 'unknown', metric: 'm1', value: null, reason_code: 'NOT_MEASURED' },
        { sample_id: 'S01', membership: 'excluded_trim', metric: 'm2', value: 0, reason_code: 'FILTERED' },
      ],
    });
    await load();
    expect(screen.getByText('Downstream handoff blocked')).toBeVisible();
    expect(screen.queryByText('Ready for handoff')).not.toBeInTheDocument();
    expect(screen.getByText('Sample membership is unknown for 1 measurement.')).toBeVisible();
    expect(screen.getByText('Quality checks · 2 measurements')).toBeVisible();
    expect(screen.getByText('Excluded at trim 1')).toBeVisible();
    expect(screen.getByText('Unknown 1')).toBeVisible();
    expect(screen.getByText('Missing')).toBeVisible();
    expect(screen.getByText('NOT_MEASURED')).toBeVisible();
    expect(screen.getByText('0')).toBeVisible();
    expect(screen.getByText('excluded_trim')).toBeVisible();
  });

  it('keeps a run-level result downloadable and moves focus to the reopened quality checks', async () => {
    runs.listRunQcMetrics.mockResolvedValue({
      generation_id: 'gen-current', matrix_columns: [], ready_handoff: false,
      metrics: [{ scope: { kind: 'run' }, sample_id: '', membership: 'unknown', metric: 'fragments', value: '4656', unit: 'count', reason_code: null }],
    });
    const { user, download } = await load();
    const status = within(screen.getByRole('region', { name: 'Result status' }));
    expect(status.getByText('Results published')).toBeVisible();
    expect(status.getByRole('link', { name: '1 downloadable file' })).toBeVisible();
    expect(status.queryByText('Whole-run download only')).toBeNull();
    expect(status.getByText('QC membership is unknown.')).toBeVisible();
    expect(status.getByText('Downstream handoff blocked')).toBeVisible();
    const summary = screen.getByText('Quality checks · 1 measurement');
    await user.click(summary);
    expect(summary.parentElement).not.toHaveAttribute('open');
    await user.click(status.getByRole('button', { name: 'Review quality checks' }));
    expect(summary).toHaveFocus();
    expect(summary.parentElement).toHaveAttribute('open');
    const table = within(screen.getByRole('table', { name: 'QC measurements' }));
    for (const text of ['Run-level', 'fragments', '4656', 'count']) {
      expect(table.getByText(text)).toBeVisible();
    }
    expect(table.queryByText('Membership')).toBeNull();
    expect(table.queryByText('Not reported')).toBeNull();
    await user.click(screen.getByText('QC details'));
    expect(screen.getByText('Recorded membership · unknown')).toBeVisible();
    await user.click(download);
    expect(artifactDownload.saveArtifactBlob).toHaveBeenCalledWith(data, 'counts.tsv');
  });

  it.each([
    { scope: undefined, sample_id: '' },
    { scope: { kind: 'run' }, sample_id: 'S1' },
    { scope: { kind: 'sample', id: 'S1' }, sample_id: 'S1' },
  ])('does not infer whole-run scope from missing or conflicting evidence (%#)', async metric => {
    runs.getRunGenerationHandoff.mockResolvedValue({ ...pinned, handoffs: [] });
    runs.listRunQcMetrics.mockResolvedValue({
      ...noMatrices, matrix_membership: undefined, ready_handoff: false, metrics: [{ ...noMatrices.metrics[0], ...metric }],
    });
    await load();
    expect(screen.getByText('Downstream handoff blocked')).toBeVisible();
    expect(screen.queryByText('Whole-run download only')).toBeNull();
    expect(screen.getByRole('columnheader', { name: 'Membership' })).toBeVisible();
  });

  it('separates run totals from unknown sample membership in a mixed QC list', async () => {
    runs.getRunGenerationHandoff.mockResolvedValue({ ...pinned, handoffs: [] });
    runs.listRunQcMetrics.mockResolvedValue({
      generation_id: 'gen-current', ready_handoff: false, matrix_columns: [],
      metrics: [...noMatrices.metrics, ...qc.metrics],
    });
    await load();
    expect(screen.getByText('Sample membership is unknown for 1 measurement.')).toBeVisible();
    expect(screen.getByText('Run-level 1')).toBeVisible();
    expect(screen.getByText('Unknown 1')).toBeVisible();
    expect(screen.queryByText('Whole-run download only')).toBeNull();
  });

  it.each([
    { artifacts: [file], next_cursor: 'next' },
    { artifacts: [file, { ...file, artifact_id: 'sample', scope: { kind: 'sample', id: 'A' } }], next_cursor: null },
  ])('requires a complete run-only inventory for the whole-run message (%#)', async page => {
    runs.getRunGenerationHandoff.mockResolvedValue({ ...pinned, handoffs: [] });
    runs.listRunQcMetrics.mockResolvedValue({ ...noMatrices, ready_handoff: false });
    runs.listRunArtifacts.mockResolvedValue({ generation_id: 'gen-current', ...page });
    renderWithProviders(<HandoffWorkbench run={run} />);
    expect(await screen.findByText('Downstream handoff blocked')).toBeVisible();
    expect(screen.queryByText('Whole-run download only')).toBeNull();
    expect(screen.queryByText('Ready for handoff')).toBeNull();
  });

  it('counts measurements even for repeated sample IDs and preserves scope, ID whitespace and exact decimals', async () => {
    const precise = '12345678901234567890123456.123456789012';
    const base = { sample_id: ' S01 ', membership: 'unknown', value: precise, reason_code: null };
    runs.listRunQcMetrics.mockResolvedValue({
      generation_id: 'gen-current', matrix_columns: [], ready_handoff: false,
      metrics: [
        { ...base, metric: 'a' }, { ...base, metric: 'b', value: '0' },
        { ...base, metric: 'c', sample_id: '', scope: { kind: 'experiment', id: 'E1' }, membership: 'published', value: '3' },
        { ...base, metric: 'd', sample_id: '', membership: 'excluded_mapping', value: '8' },
      ],
    });
    await load();
    expect(screen.getByText('Sample membership is unknown for 2 measurements.')).toBeVisible();
    expect(screen.getByText('Counts are per measurement. A sample can appear more than once.')).toBeVisible();
    expect(screen.getByText('Unknown 2')).toBeVisible();
    const table = screen.getByRole('table', { name: 'QC measurements' });
    expect(within(table).getByText(precise)).toBeVisible();
    expect(within(table).getAllByText('" S01 "')).toHaveLength(2);
    expect(table).toHaveTextContent('experiment "E1"');
    expect(table).not.toHaveTextContent('Run-level');
  });

  it('preserves legacy run scope and distinguishes unavailable measurements with the same reason', async () => {
    const common = { sample_id: '', membership: 'unknown', value: null, reason_code: 'NOT_MEASURED' };
    runs.listRunQcMetrics.mockResolvedValue({
      generation_id: 'gen-current', matrix_columns: [], ready_handoff: false,
      metrics: [
        { ...common, metric: 'legacy', scope: 'run', value: '17', reason_code: null },
        { ...common, metric: 'pooled', scope: 'experiment', experiment_id: 'E1', value: '8', reason_code: null },
        { ...common, metric: 'first', status: 'not_applicable' },
        { ...common, metric: 'second', status: 'missing' },
      ],
    });
    await load();
    const table = screen.getByRole('table', { name: 'QC measurements' });
    expect(within(table).getByRole('row', { name: /legacy/ })).toHaveTextContent('Run-level');
    expect(within(table).getByRole('row', { name: /pooled/ })).toHaveTextContent('experiment "E1"');
    expect(within(table).getByRole('row', { name: /first/ })).toHaveTextContent('Not applicable');
    expect(within(table).getByRole('row', { name: /second/ })).toHaveTextContent('Missing');
  });

  it('respects a server block with no measurements and never infers run success from a bundle', async () => {
    runs.listRunQcMetrics.mockResolvedValue({ generation_id: 'gen-current', metrics: [], matrix_columns: [], ready_handoff: false });
    runs.listRunArtifacts.mockResolvedValue({ generation_id: 'gen-current', artifacts: [{ ...file, size_bytes: -1 }], next_cursor: null });
    renderWithProviders(<HandoffWorkbench run={{ ...run, state: 'failed' }} />);
    const status = await screen.findByRole('region', { name: 'Result status' });
    expect(status).toHaveTextContent('Run failed');
    expect(status).toHaveTextContent('Downstream handoff blocked');
    expect(status).not.toHaveTextContent(/Run succeeded|Results published|downloadable|unknown membership/);
    expect(screen.queryByRole('button', { name: 'Review quality checks' })).not.toBeInTheDocument();
    expect(screen.getByRole('button', { name: 'Download bundle.json' })).toBeEnabled();
  });
});
