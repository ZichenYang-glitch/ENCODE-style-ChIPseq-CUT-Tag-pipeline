import { act, render, renderHook, screen, waitFor } from '@testing-library/react';
import userEvent from '@testing-library/user-event';
import type { ReactNode } from 'react';
import { describe, expect, it, vi, beforeEach, afterEach } from 'vitest';
import { ApiError } from '../../../api/fetcher';
import { SampleTable } from '../samples/SampleTable';
import { TestProviders } from '../../../test/test-utils';
import { changedSettings, localDraftCopy, reviewAgentPatch } from './draftFeedback';
import { useIntakeWorkbench } from './useIntakeWorkbench';

const api = vi.hoisted(() => ({
  getWorkflowSchema: vi.fn(),
  getIntakeDraft: vi.fn(),
  putIntakeDraft: vi.fn(),
  validateWorkflow: vi.fn(),
  createRun: vi.fn(),
}));
vi.mock('../../../api/generated/workflows/workflows', () => api);

const schemaResponse = {
  schema_version: '1.0.0',
  schema_dialect: 'https://json-schema.org/draft/2020-12/schema' as const,
  contract_sha256: 'a'.repeat(64),
  coverage: { config: 'complete', samples: 'complete', options: 'complete' },
  authoring_modes: { config: ['schema_form', 'yaml'], samples: ['tsv_upload', 'inline_table'], options: ['schema_form'] },
  input_modes: { config: ['object'], samples: ['inline_rows'], options: ['object'] },
  limits: { max_request_bytes: 2_097_152, max_sample_rows: 2_000, max_sample_columns: 64, max_sample_column_name_length: 128, max_sample_cell_length: 4_096 },
  config_schema: {
    $schema: 'https://json-schema.org/draft/2020-12/schema',
    type: 'object',
    properties: { threads: { type: 'integer', default: 8, minimum: 1 } },
    additionalProperties: false,
  },
  option_schema: {
    $schema: 'https://json-schema.org/draft/2020-12/schema',
    type: 'object',
    properties: { strict_inputs: { type: 'boolean', default: false } },
    additionalProperties: false,
  },
  sample_schema: {
    $schema: 'https://json-schema.org/draft/2020-12/schema',
    type: 'array',
    items: {
      type: 'object',
      required: ['sample'],
      additionalProperties: false,
      properties: { sample: { type: 'string', minLength: 1 } },
    },
  },
};

const baseDraft = {
  schema_version: 'intake-draft-workbench-v1' as const,
  draft_id: 'draft-1',
  workflow_id: 'pack-1',
  pack_id: 'pack-1',
  revision: 2,
  contract_sha256: 'a'.repeat(64),
  updated_at: '2026-12-11T00:00:00Z',
  config: { threads: 8 },
  options: { strict_inputs: false },
  yaml_text: 'threads: 8\n',
  reference_profile_revision_id: null,
  sample_rows: [{ row_id: 'row-1', cells: { sample: 'S1' } }],
  intake: {},
  pairing_confirmation: null,
};

function wrapper({ children }: { children: ReactNode }) {
  return <TestProviders>{children}</TestProviders>;
}

describe('unsaved number recovery', () => {
  const saved = { ...baseDraft, config: { score_min: 42, threshold: 7.25 }, options: { levels: [3, 4] } };
  const local = {
    config: { score: 5, score_min: 900719925474099, new_field: 1 },
    options: { levels: [9, 5] }, rows: baseDraft.sample_rows, pairing_confirmation: null,
  };
  const invalid = new Map([
    ['root_score_min', { text: '9007199254740993', message: 'Unsafe integer' }],
    ['root_threshold', { text: 'NaN', message: 'Invalid' }],
    ['root_new_field', { text: '1e−2', message: 'Invalid' }],
    ['options_levels_1', { text: '5,6', message: 'Invalid' }],
  ]);

  it('backs up raw text and saved fields without losing independent edits', () => {
    expect(localDraftCopy(saved, local, invalid)).toEqual({
      identity: saved,
      workbench: { ...local, config: { score: 5, score_min: 42, threshold: 7.25 }, options: { levels: [9, 4] } },
      invalid_inputs: { root_score_min: '9007199254740993', root_threshold: 'NaN', root_new_field: '1e−2', options_levels_1: '5,6' },
    });
    expect(localDraftCopy(saved, local, new Map())).toEqual({ identity: saved, workbench: local });
    expect(local.config.score_min).toBe(900719925474099);
  });

  it('marks only the affected settings and keeps the YAML document intact', () => {
    const schema = { type: 'object' as const, properties: { threshold: { type: 'number' as const } } };
    const changes = changedSettings('config', schema, local.config, invalid);
    expect(changes.map(x => [x.path, x.value])).toEqual([
      ['config.score', '5'], ['config.score_min', 'Invalid input (not saved)'],
      ['config.new_field', 'Invalid input (not saved)'], ['config.threshold', 'Invalid input (not saved)'],
    ]);
    const text = 'score: 5\nscore_min: 9007199254740993\n';
    const yaml = new Map([['yaml', { text, message: 'Unsafe integer' }]]);
    expect(localDraftCopy(saved, local, yaml)).toEqual({
      identity: saved, workbench: { ...local, config: saved.config }, invalid_inputs: { yaml: text },
    });
    expect(changedSettings('config', schema, local.config, yaml)).toEqual([
      { path: 'config', label: 'YAML', value: 'Invalid input (not saved)' },
    ]);
  });

  it('disambiguates colliding nested and underscore keys via invalidInputPaths without reverting valid edits', () => {
    const collidingSaved = {
      ...baseDraft,
      config: { count: { limit: 7, other: 1 }, count_limit: 9 },
    };
    const collidingLocal = {
      config: { count: { limit: 8, other: 2 }, count_limit: 9 },
      options: {},
      rows: baseDraft.sample_rows,
      pairing_confirmation: null,
    };
    const flatInvalid = new Map([['root_count_limit', { text: '3.5', message: 'Whole number' }]]);
    const flatPaths = new Map<string, readonly string[]>([['root_count_limit', ['config', 'count_limit']]]);
    const collidingSchema = {
      type: 'object' as const,
      properties: {
        count: { type: 'object' as const, title: 'Count settings', properties: { limit: { type: 'integer' as const }, other: { type: 'integer' as const } } },
        count_limit: { type: 'integer' as const, title: 'Count limit' },
      },
      'x-helixweave-parameters': [
        { name: 'count', group: 'Execution', status: 'editable' },
        { name: 'count_limit', group: 'Execution', status: 'editable' },
      ],
    };

    // Edited count.limit=8 stays intact when sibling count_limit is invalid.
    expect(localDraftCopy(collidingSaved, collidingLocal, flatInvalid, flatPaths)).toEqual({
      identity: collidingSaved,
      workbench: { ...collidingLocal, config: { count: { limit: 8, other: 2 }, count_limit: 9 } },
      invalid_inputs: { root_count_limit: '3.5' },
    });
    expect(changedSettings('config', collidingSchema, collidingLocal.config, flatInvalid, flatPaths).map(x => [x.path, x.value])).toEqual([
      ['config.count', '{"limit":8,"other":2}'],
      ['config.count_limit', 'Invalid input (not saved)'],
    ]);

    // Reverse: nested count.limit invalid (re-keyed to root_count) preserves count.other=2 and count_limit=8.
    const nestedLocal = {
      config: { count: { limit: 3, other: 2 }, count_limit: 8 },
      options: {},
      rows: baseDraft.sample_rows,
      pairing_confirmation: null,
    };
    const nestedInvalid = new Map([['root_count', { text: '3.5', message: 'Whole number' }]]);
    const nestedPaths = new Map<string, readonly string[]>([['root_count', ['config', 'count', 'limit']]]);
    expect(localDraftCopy(collidingSaved, nestedLocal, nestedInvalid, nestedPaths)).toEqual({
      identity: collidingSaved,
      workbench: { ...nestedLocal, config: { count: { limit: 7, other: 2 }, count_limit: 8 } },
      invalid_inputs: { root_count: '3.5' },
    });
    expect(changedSettings('config', collidingSchema, nestedLocal.config, nestedInvalid, nestedPaths).map(x => [x.path, x.value])).toEqual([
      ['config.count', 'Invalid input (not saved)'],
      ['config.count_limit', '8'],
    ]);
  });
});

describe('draft revision checks on recovery', () => {
  beforeEach(() => {
    vi.resetAllMocks();
    api.getWorkflowSchema.mockResolvedValue(schemaResponse);
    api.getIntakeDraft.mockResolvedValue(baseDraft);
  });
  afterEach(() => {
    vi.useRealTimers();
    vi.restoreAllMocks();
  });

  async function openDraft() {
    const { result } = renderHook(() => useIntakeWorkbench('pack-1'), { wrapper });
    await waitFor(() => expect(result.current.ready).toBe(true));
    return result;
  }

  it('ignores a double click and stops before creation if the revision needs checking', async () => {
    let release!: (value: unknown) => void;
    api.validateWorkflow.mockImplementationOnce(() => new Promise(resolve => { release = resolve; }));
    const result = await openDraft();
    let pending!: Promise<void>;
    act(() => {
      pending = result.current.submitReview('prepare');
      void result.current.submitReview('prepare');
      document.dispatchEvent(new Event('freeze'));
    });
    expect(api.validateWorkflow).toHaveBeenCalledTimes(1);
    expect(result.current.revisionCheck).toBe('paused');
    await act(async () => {
      release({ valid: true, issues: [], snapshot_id: 'old', snapshot_sha256: 'b'.repeat(64) });
      await pending;
    });
    await act(async () => { document.dispatchEvent(new Event('resume')); });
    expect(result.current.revisionCheck).toBeNull();
    expect(result.current.validation).toBeNull();
    expect(result.current.validating).toBe(false);
    expect(api.createRun).not.toHaveBeenCalled();
  });

  const importedPatch = {
    schema_version: 'intake-patch-v1' as const, proposal_id: 'p1', agent_id: 'local',
    draft_id: baseDraft.draft_id, base_revision: 2, contract_sha256: baseDraft.contract_sha256,
    commands: [{ type: 'set_cell' as const, row_id: 'row-1', column: 'sample', value: 'S2' }],
  };

  async function prepareWithoutReceipt() {
    const result = await openDraft();
    api.validateWorkflow.mockResolvedValue({ valid: true, issues: [], snapshot_id: 'snap', snapshot_sha256: 'c'.repeat(64) });
    api.createRun.mockRejectedValue(new TypeError('Connection reset'));
    await act(() => result.current.submitReview('prepare'));
    expect(result.current.pendingStep).toBe('retry');
    return result;
  }

  it.each(['pairing', 'import'])('keeps the same retry after a rejected %s and drops it when the revision advances', async kind => {
    const result = await prepareWithoutReceipt();
    api.putIntakeDraft.mockRejectedValueOnce(new ApiError(422, 'INVALID_REQUEST', 'Rejected'))
      .mockResolvedValueOnce({ ...baseDraft, revision: 3, sample_rows: [{ row_id: 'row-1', cells: { sample: 'S2' } }] });
    const apply = (proposal_id: string) => kind === 'import'
      ? result.current.applyAgentPatch({ ...importedPatch, proposal_id })
      : result.current.applyPairing({
        draft_id: baseDraft.draft_id, base_revision: 2, contract_sha256: baseDraft.contract_sha256,
        proposal_id, proposal_digest: 'd'.repeat(64),
      });
    await act(async () => { await expect(apply('p1')).rejects.toBeInstanceOf(ApiError); });
    expect(result.current.saveState).toBe('saved');
    expect(result.current.draft).toEqual(baseDraft);
    expect(result.current.state.rows).toEqual(baseDraft.sample_rows);
    expect(result.current.pendingStep).toBe('retry');
    expect(api.createRun).toHaveBeenCalledTimes(1);
    await act(() => result.current.submitReview('prepare'));
    expect(api.putIntakeDraft).toHaveBeenCalledTimes(1);
    expect(api.validateWorkflow).toHaveBeenCalledTimes(1);
    expect(api.createRun).toHaveBeenCalledTimes(2);
    expect(api.createRun.mock.calls[1]).toEqual(api.createRun.mock.calls[0]);
    await act(() => apply('p2'));
    expect(result.current.draft?.revision).toBe(3);
    expect(result.current.state.rows[0].cells.sample).toBe('S2');
    expect(result.current.pendingStep).toBeUndefined();
    expect(result.current.validation).toBeNull();
  });

  it('restores the original request only after verifying an unchanged draft with a lost proposal receipt', async () => {
    const result = await prepareWithoutReceipt();
    api.putIntakeDraft.mockRejectedValueOnce(new TypeError('Lost proposal receipt'));
    await act(async () => { await expect(result.current.applyAgentPatch(importedPatch)).rejects.toThrow('Lost proposal receipt'); });
    expect(result.current.saveState).toBe('unconfirmed');
    expect(result.current.pendingStep).toBeUndefined();
    expect(result.current.validation).toBeNull();
    await expect(result.current.saveNow()).rejects.toThrow(/revision/);
    await act(() => result.current.submitReview('prepare'));
    expect(api.putIntakeDraft).toHaveBeenCalledTimes(1);
    expect(api.validateWorkflow).toHaveBeenCalledTimes(1);
    expect(api.createRun).toHaveBeenCalledTimes(1);
    api.getIntakeDraft.mockRejectedValueOnce(new TypeError('Disconnected'));
    await act(() => result.current.checkRevision());
    expect(result.current.revisionCheck).toBe('failed');
    await act(() => result.current.submitReview('prepare'));
    await act(() => result.current.checkRevision());
    expect(api.getIntakeDraft.mock.calls[2][1].cache).toBe('no-store');
    expect(result.current.saveState).toBe('saved');
    expect(result.current.issues[0].message).toContain('still at revision 2');
    expect(result.current.pendingStep).toBe('retry');
    expect(api.createRun).toHaveBeenCalledTimes(1);
    await act(() => result.current.submitReview('prepare'));
    expect(api.createRun).toHaveBeenCalledTimes(2);
    expect(api.createRun.mock.calls[1]).toEqual(api.createRun.mock.calls[0]);
    expect(api.validateWorkflow).toHaveBeenCalledTimes(1);
    expect(api.putIntakeDraft).toHaveBeenCalledTimes(1);
  });

  it('keeps edits made during proposal recovery local until an explicit save', async () => {
    const result = await prepareWithoutReceipt();
    api.putIntakeDraft.mockRejectedValueOnce(new ApiError(504, 'TIMEOUT', 'Gateway timeout'))
      .mockImplementationOnce(async (_, body) => ({ ...baseDraft, ...body, revision: 3 }));
    await act(async () => { await expect(result.current.applyAgentPatch(importedPatch)).rejects.toBeInstanceOf(ApiError); });
    let release!: (value: typeof baseDraft) => void;
    api.getIntakeDraft.mockImplementationOnce(() => new Promise(resolve => { release = resolve; }));
    await act(async () => { void result.current.checkRevision(); });
    expect(result.current.revisionCheck).toBe('checking');
    vi.useFakeTimers();
    act(() => result.current.updateConfig({ threads: 37 }));
    await act(async () => release(baseDraft));
    await act(async () => { await vi.advanceTimersByTimeAsync(1000); });
    expect(result.current.saveState).toBe('unconfirmed');
    expect(result.current.pendingStep).toBeUndefined();
    expect(result.current.state.config).toEqual({ threads: 37 });
    expect(api.putIntakeDraft).toHaveBeenCalledTimes(1);
    await act(async () => { await result.current.saveNow(); });
    expect(api.putIntakeDraft).toHaveBeenCalledTimes(2);
    const body = api.putIntakeDraft.mock.calls[1][1];
    expect(body).toMatchObject({ base_revision: 2, config: { threads: 37 }, sample_rows: baseDraft.sample_rows });
    expect(body).not.toHaveProperty('commands');
    expect(body).not.toHaveProperty('proposal_id');
    expect(api.createRun).toHaveBeenCalledTimes(1);
  });

  describe('reachable draft with an offline browser hint', () => {
    beforeEach(() => { vi.spyOn(navigator, 'onLine', 'get').mockReturnValue(false); });

    it('waits for the first identity check before saving the latest edit once', async () => {
      let release!: (value: typeof baseDraft) => void;
      api.getIntakeDraft.mockResolvedValueOnce(baseDraft)
        .mockImplementationOnce(() => new Promise(resolve => { release = resolve; }));
      api.putIntakeDraft.mockImplementationOnce(async (_, body) => ({ ...baseDraft, ...body, revision: 3 }));
      const result = await openDraft();
      expect(result.current.revisionCheck).toBe('checking');
      expect(api.getIntakeDraft.mock.calls[1][1].cache).toBe('no-store');
      vi.useFakeTimers();
      act(() => result.current.updateConfig({ threads: 17 }));
      await act(async () => { await vi.advanceTimersByTimeAsync(1000); });
      expect(api.putIntakeDraft).not.toHaveBeenCalled();
      act(() => result.current.updateConfig({ threads: 37 }));
      await act(async () => release(baseDraft));
      await act(async () => { await vi.advanceTimersByTimeAsync(2000); });
      expect(api.getIntakeDraft).toHaveBeenCalledTimes(2);
      expect(api.putIntakeDraft).toHaveBeenCalledTimes(1);
      expect(api.putIntakeDraft).toHaveBeenCalledWith('pack-1', expect.objectContaining({ base_revision: 2, config: { threads: 37 } }));
    });

    it('keeps hidden edits local and retries a failed visible check without an online event', async () => {
      const result = await openDraft();
      const visibility = vi.spyOn(document, 'visibilityState', 'get');
      api.getIntakeDraft.mockRejectedValueOnce(new Error('Unreachable')).mockResolvedValueOnce({ ...baseDraft, draft_id: 'other' });
      vi.useFakeTimers();
      await act(async () => {
        visibility.mockReturnValue('hidden');
        document.dispatchEvent(new Event('visibilitychange'));
        result.current.updateConfig({ threads: 37 });
        await result.current.checkRevision();
        await vi.advanceTimersByTimeAsync(1000);
      });
      expect(api.getIntakeDraft).toHaveBeenCalledTimes(2);
      await act(async () => {
        visibility.mockReturnValue('visible');
        document.dispatchEvent(new Event('visibilitychange'));
        document.dispatchEvent(new Event('resume'));
      });
      expect(result.current.revisionCheck).toBe('failed');
      await act(async () => { await vi.advanceTimersByTimeAsync(2000); });
      expect(api.getIntakeDraft).toHaveBeenCalledTimes(3);
      await act(async () => result.current.checkRevision());
      expect(result.current.saveState).toBe('conflict');
      expect(result.current.state.config).toEqual({ threads: 37 });
      expect(api.putIntakeDraft).not.toHaveBeenCalled();
    });

    it('allows explicit reload after an offline event detects a newer local draft', async () => {
      const result = await openDraft();
      const newer = { ...baseDraft, revision: 3 };
      api.getIntakeDraft.mockResolvedValue(newer);
      try {
        await act(async () => { window.dispatchEvent(new Event('offline')); });
        expect(result.current.saveState).toBe('conflict');
        await act(async () => { void result.current.loadServerDraft(); });
        await waitFor(() => expect(result.current.draft?.revision).toBe(3));
        expect(result.current.revisionCheck).toBeNull();
        expect(api.getWorkflowSchema).toHaveBeenCalledTimes(2);
        expect(api.getIntakeDraft).toHaveBeenCalledTimes(5);
        expect(api.putIntakeDraft).not.toHaveBeenCalled();
      } finally {
        // Restore the query client's shared event listener for the remaining tests.
        window.dispatchEvent(new Event('online'));
      }
    });
  });

  it('checks the first load if it started before a tab switch and finished after returning', async () => {
    let deliver!: (value: typeof baseDraft) => void;
    api.getIntakeDraft.mockImplementationOnce(() => new Promise(resolve => { deliver = resolve; }))
      .mockResolvedValueOnce({ ...baseDraft, revision: 3 });
    const { result } = renderHook(() => useIntakeWorkbench('pack-1'), { wrapper });
    await waitFor(() => expect(api.getIntakeDraft).toHaveBeenCalledTimes(1));
    const visibility = vi.spyOn(document, 'visibilityState', 'get');
    await act(async () => {
      visibility.mockReturnValue('hidden');
      document.dispatchEvent(new Event('visibilitychange'));
      visibility.mockReturnValue('visible');
      document.dispatchEvent(new Event('visibilitychange'));
    });
    expect(api.getIntakeDraft).toHaveBeenCalledTimes(1);
    await act(async () => deliver(baseDraft));
    await waitFor(() => expect(result.current.saveState).toBe('conflict'));
    expect(api.getIntakeDraft).toHaveBeenCalledTimes(2);
    expect(result.current.draft?.revision).toBe(2);
    expect(api.putIntakeDraft).not.toHaveBeenCalled();
  });

  async function reloadAcrossTabSwitch(delivery: 'hidden' | 'visible') {
    const result = await openDraft();
    const loaded = { ...baseDraft, revision: 3, config: { threads: 83 } };
    api.getIntakeDraft.mockResolvedValueOnce(loaded);
    act(() => result.current.updateConfig({ threads: 23 }));
    await act(async () => {
      window.dispatchEvent(new Event('offline'));
      window.dispatchEvent(new Event('online'));
    });
    expect(result.current.saveState).toBe('conflict');
    const visibility = vi.spyOn(document, 'visibilityState', 'get');
    const show = (state: DocumentVisibilityState) => {
      visibility.mockReturnValue(state);
      document.dispatchEvent(new Event('visibilitychange'));
    };
    let deliver!: (value: typeof loaded) => void;
    let verify!: (value: typeof loaded) => void;
    let fail!: (error: Error) => void;
    api.getIntakeDraft.mockImplementationOnce(() => new Promise(resolve => { deliver = resolve; }))
      .mockImplementationOnce(() => new Promise((resolve, reject) => { verify = resolve; fail = reject; }));
    let reload!: Promise<void>;
    act(() => { reload = result.current.loadServerDraft(); });
    await act(async () => {
      show('hidden');
      if (delivery === 'visible') show('visible');
      deliver(loaded);
      await reload;
    });
    if (delivery === 'hidden') {
      expect(api.getIntakeDraft).toHaveBeenCalledTimes(3);
      await act(async () => show('visible'));
    }
    expect(api.getIntakeDraft).toHaveBeenCalledTimes(4);
    expect(api.getIntakeDraft.mock.calls[3][1].cache).toBe('no-store');
    expect(result.current.draft).toEqual(loaded);
    expect(result.current.revisionCheck).toBe('checking');
    return { result, loaded, verify, fail };
  }

  it.each(['hidden', 'visible'] as const)('checks an explicit reload delivered while %s before allowing writes', async delivery => {
    const { result, loaded, verify } = await reloadAcrossTabSwitch(delivery);
    const grant = result.current;
    await grant.submitReview('prepare');
    await expect(grant.applyAgentPatch({
      schema_version: 'intake-patch-v1', proposal_id: 'p1', agent_id: 'local',
      draft_id: loaded.draft_id, contract_sha256: loaded.contract_sha256, base_revision: loaded.revision,
      commands: [{ type: 'set_cell', row_id: 'row-1', column: 'sample', value: '97' }],
    })).rejects.toThrow(/revision/);
    expect(api.validateWorkflow).not.toHaveBeenCalled();
    vi.useFakeTimers();
    act(() => result.current.updateConfig({ threads: 97 }));
    await act(async () => { await vi.advanceTimersByTimeAsync(1000); });
    await act(async () => verify(delivery === 'hidden' ? { ...loaded, revision: 4 } : { ...loaded, draft_id: 'other' }));
    expect(result.current.saveState).toBe('conflict');
    expect(result.current.state.config).toEqual({ threads: 97 });
    await expect(grant.saveNow()).rejects.toBeInstanceOf(ApiError);
    expect(api.putIntakeDraft).not.toHaveBeenCalled();
  });

  it('saves the latest edit once when retrying a failed check confirms the reloaded revision', async () => {
    const { result, loaded, fail } = await reloadAcrossTabSwitch('visible');
    api.getIntakeDraft.mockResolvedValueOnce(loaded);
    api.putIntakeDraft.mockImplementationOnce(async (_, body) => ({ ...loaded, ...body, revision: 4 }));
    vi.useFakeTimers();
    act(() => result.current.updateConfig({ threads: 31 }));
    await act(async () => fail(new Error('Unavailable')));
    act(() => result.current.updateConfig({ threads: 37 }));
    await act(async () => { await vi.advanceTimersByTimeAsync(1000); });
    expect(result.current.revisionCheck).toBe('failed');
    expect(api.getIntakeDraft).toHaveBeenCalledTimes(4);
    await expect(result.current.saveNow()).rejects.toThrow(/revision/);
    expect(api.putIntakeDraft).not.toHaveBeenCalled();
    await act(async () => result.current.checkRevision());
    await act(async () => { await vi.advanceTimersByTimeAsync(1600); });
    expect(api.getIntakeDraft).toHaveBeenCalledTimes(5);
    expect(api.putIntakeDraft).toHaveBeenCalledTimes(1);
    expect(api.putIntakeDraft).toHaveBeenCalledWith('pack-1', expect.objectContaining({ base_revision: 3, config: { threads: 37 } }));
  });

  it('waits for both visibility and connectivity, then saves only the latest edit after one matching GET', async () => {
    const result = await openDraft();
    const visibility = vi.spyOn(document, 'visibilityState', 'get');
    let release!: (value: typeof baseDraft) => void;
    api.getIntakeDraft.mockImplementationOnce(() => new Promise(resolve => { release = resolve; }));
    api.putIntakeDraft.mockImplementationOnce(async (_, body) => ({ ...baseDraft, ...body, revision: 3 }));
    vi.useFakeTimers();
    act(() => result.current.updateConfig({ threads: 17 }));
    await act(async () => {
      visibility.mockReturnValue('hidden');
      document.dispatchEvent(new Event('visibilitychange'));
      window.dispatchEvent(new Event('offline'));
      window.dispatchEvent(new Event('online'));
      await vi.advanceTimersByTimeAsync(1000);
    });
    expect(api.getIntakeDraft).toHaveBeenCalledTimes(1);
    await act(async () => {
      visibility.mockReturnValue('visible');
      document.dispatchEvent(new Event('visibilitychange'));
      document.dispatchEvent(new Event('resume'));
    });
    act(() => result.current.updateConfig({ threads: 19 }));
    await act(async () => { await vi.advanceTimersByTimeAsync(1000); });
    expect(api.putIntakeDraft).not.toHaveBeenCalled();
    await act(async () => release(baseDraft));
    await act(async () => { await vi.advanceTimersByTimeAsync(800); });
    expect(api.getIntakeDraft).toHaveBeenCalledTimes(2);
    expect(api.getWorkflowSchema).toHaveBeenCalledTimes(1);
    expect(api.putIntakeDraft).toHaveBeenCalledTimes(1);
    expect(api.putIntakeDraft).toHaveBeenCalledWith('pack-1', expect.objectContaining({ base_revision: 2, config: { threads: 19 } }));
    expect(result.current.saveState).toBe('saved');
  });

  it('blocks a retained proposal and snapshot callback and ignores a superseded GET even if it resolves after abort', async () => {
    const result = await openDraft();
    const grant = result.current;
    const patch = {
      schema_version: 'intake-patch-v1' as const, proposal_id: 'p1', agent_id: 'local',
      draft_id: baseDraft.draft_id, contract_sha256: baseDraft.contract_sha256, base_revision: 2,
      commands: [{ type: 'set_cell' as const, row_id: 'row-1', column: 'sample', value: '31' }],
    };
    let release!: (value: typeof baseDraft) => void;
    api.getIntakeDraft.mockImplementationOnce(() => new Promise(resolve => { release = resolve; }))
      .mockResolvedValueOnce({ ...baseDraft, revision: 3 });
    const resume = () => act(async () => {
      document.dispatchEvent(new Event('freeze'));
      document.dispatchEvent(new Event('resume'));
    });
    await resume();
    await expect(grant.applyAgentPatch(patch)).rejects.toThrow(/revision/);
    await grant.submitReview('prepare');
    expect(api.validateWorkflow).not.toHaveBeenCalled();
    await resume();
    expect(api.getIntakeDraft.mock.calls[1][1].signal.aborted).toBe(true);
    expect(result.current.saveState).toBe('conflict');
    await act(async () => release(baseDraft));
    await resume();
    expect(api.getIntakeDraft).toHaveBeenCalledTimes(3);
    expect(result.current.draft?.revision).toBe(2);
    await expect(grant.applyAgentPatch(patch)).rejects.toBeInstanceOf(ApiError);
    expect(api.putIntakeDraft).not.toHaveBeenCalled();
  });

  it('compares against our own in-flight PUT acknowledgement before permitting the next save', async () => {
    const result = await openDraft();
    let release!: (value: typeof baseDraft) => void;
    const saved = { ...baseDraft, revision: 3, config: { threads: 17 } };
    api.putIntakeDraft.mockImplementationOnce(() => new Promise(resolve => { release = resolve; }));
    api.getIntakeDraft.mockResolvedValue(saved);
    act(() => result.current.updateConfig(saved.config));
    await act(async () => { void result.current.saveNow(); });
    act(() => result.current.updateConfig({ threads: 19 }));
    await act(async () => {
      window.dispatchEvent(new Event('offline'));
      window.dispatchEvent(new Event('online'));
    });
    expect(api.getIntakeDraft).toHaveBeenCalledTimes(1);
    await act(async () => release(saved));
    expect(api.getIntakeDraft).toHaveBeenCalledTimes(2);
    expect(result.current.saveState).toBe('dirty');
    expect(result.current.state.config).toEqual({ threads: 19 });
    expect(result.current.draft?.revision).toBe(3);
  });

  it.each([{ draft_id: 'draft-2' }, { contract_sha256: 'b'.repeat(64) }, { pack_lock_sha256: 'c'.repeat(64) }])(
    'freezes changed identity %o at the same revision and preserves local input', async (change) => {
      const result = await openDraft();
      api.getIntakeDraft.mockResolvedValue({ ...baseDraft, ...change });
      act(() => result.current.updateConfig({ threads: 17 }));
      await act(async () => {
        window.dispatchEvent(new Event('offline'));
        window.dispatchEvent(new Event('online'));
      });
      expect(result.current.saveState).toBe('conflict');
      expect(result.current.draft).toEqual(baseDraft);
      expect(result.current.state.config).toEqual({ threads: 17 });
      await expect(result.current.saveNow()).rejects.toBeInstanceOf(ApiError);
      expect(api.putIntakeDraft).not.toHaveBeenCalled();
    });
});

describe('useIntakeWorkbench contract alignment and conflict freeze', () => {
  beforeEach(() => {
    vi.clearAllMocks();
  });

  it.each([
    { revision: 0, expected: { threads: 8 } },
    { revision: 2, expected: {} },
  ])('initializes ordinary defaults only for new drafts (revision $revision)', async ({ revision, expected }) => {
    api.getWorkflowSchema.mockResolvedValue(schemaResponse);
    api.getIntakeDraft.mockResolvedValueOnce({ ...baseDraft, revision, config: {}, yaml_text: '{}\n' });
    const { result } = renderHook(() => useIntakeWorkbench('pack-1'), { wrapper });
    await waitFor(() => expect(result.current.ready).toBe(true));
    expect(result.current.state.config).toEqual(expected);
    expect(api.putIntakeDraft).not.toHaveBeenCalled();
  });

  it('sends flat PutIntakeDraftRequestV1, freezes all submit paths on 409 until loadServerDraft, and sends IntakePatchV1 directly', async () => {
    api.getWorkflowSchema.mockResolvedValue(schemaResponse);
    api.getIntakeDraft
      .mockResolvedValueOnce(baseDraft)
      .mockResolvedValueOnce({ ...baseDraft, revision: 3, config: { threads: 16 } });
    api.putIntakeDraft
      .mockResolvedValueOnce({ ...baseDraft, revision: 3, config: { threads: 16 } })
      .mockRejectedValueOnce(new ApiError(409, 'REVISION_CONFLICT', 'Stale revision'))
      .mockResolvedValueOnce({ ...baseDraft, revision: 4, config: { threads: 16 }, sample_rows: [{ row_id: 'row-1', cells: { sample: 'S2' } }] });

    const { result } = renderHook(() => useIntakeWorkbench('pack-1'), { wrapper });
    await waitFor(() => expect(result.current.ready).toBe(true));

    await act(async () => {
      await result.current.saveNow({ ...result.current.state, config: { threads: 16 } });
    });
    expect(api.putIntakeDraft).toHaveBeenNthCalledWith(1, 'pack-1', {
      draft_id: 'draft-1',
      base_revision: 2,
      contract_sha256: 'a'.repeat(64),
      config: { threads: 16 },
      options: { strict_inputs: false },
      sample_rows: [{ row_id: 'row-1', cells: { sample: 'S1' } }],
      yaml_text: 'threads: 16\n',
      reference_profile_revision_id: null,
    });

    let conflictError: unknown;
    await act(async () => {
      try {
        await result.current.saveNow();
      } catch (err) {
        conflictError = err;
      }
    });
    expect(conflictError).toBeInstanceOf(ApiError);
    expect(result.current.saveState).toBe('conflict');

    act(() => {
      result.current.replaceState({ ...result.current.state, config: { threads: 32 } });
    });
    expect(result.current.saveState).toBe('conflict');
    expect(result.current.state.config).toEqual({ threads: 16 });

    const patch = {
      schema_version: 'intake-patch-v1' as const,
      proposal_id: 'prop-1',
      agent_id: 'offline-agent',
      draft_id: 'draft-1',
      base_revision: 3,
      contract_sha256: 'a'.repeat(64),
      commands: [{ type: 'set_cell' as const, row_id: 'row-1', column: 'sample', value: 'S2' }],
    };

    await expect(result.current.applyAgentPatch(patch)).rejects.toBeInstanceOf(ApiError);
    await expect(result.current.applyPairing({ proposal_id: 'p1', proposal_digest: 'd1' })).rejects.toBeInstanceOf(ApiError);
    await act(async () => {
      await result.current.submitReview('prepare');
    });
    expect(api.validateWorkflow).not.toHaveBeenCalled();
    expect(api.putIntakeDraft).toHaveBeenCalledTimes(2);

    await act(async () => {
      await result.current.loadServerDraft();
    });
    expect(result.current.saveState).toBe('saved');

    await act(async () => {
      await result.current.applyAgentPatch(patch);
    });
    expect(api.putIntakeDraft).toHaveBeenNthCalledWith(3, 'pack-1', patch);
    expect(result.current.saveState).toBe('saved');
  });

  it.each([0, 1])('reopens the new pack at revision %i after a first-save conflict, without replaying edits', async (revision) => {
    const first = { ...baseDraft, revision: 0, sample_rows: [], pack_lock_sha256: 'b'.repeat(64) };
    const next = { ...baseDraft, revision, draft_id: 'draft-2', sample_rows: revision ? baseDraft.sample_rows : [], pack_lock_sha256: 'c'.repeat(64) };
    api.getWorkflowSchema.mockResolvedValue(schemaResponse);
    api.getIntakeDraft.mockResolvedValueOnce(first).mockResolvedValueOnce(next);
    api.putIntakeDraft.mockRejectedValueOnce(new ApiError(409, 'REVISION_CONFLICT', 'Pack changed.'));
    const { result } = renderHook(() => useIntakeWorkbench('pack-1'), { wrapper });
    await waitFor(() => expect(result.current.ready).toBe(true));
    act(() => result.current.updateConfig({ threads: 32 }));
    await act(async () => { await expect(result.current.saveNow()).rejects.toBeInstanceOf(ApiError); });
    expect(result.current.saveState).toBe('conflict');
    expect(result.current.state.config).toEqual({ threads: 32 });
    await act(async () => { await result.current.loadServerDraft(); });
    expect(result.current.saveState).toBe('saved');
    expect(result.current.draft).toEqual(next);
    expect(result.current.state.config).toEqual(next.config);
    expect(result.current.state.rows).toEqual(next.sample_rows);
    expect(api.putIntakeDraft).toHaveBeenCalledTimes(1);
  });

  it('refuses an unmatched contract and protects the local copy if a conflict reload fails', async () => {
    api.getWorkflowSchema.mockResolvedValue(schemaResponse);
    api.getIntakeDraft.mockResolvedValueOnce({ ...baseDraft, contract_sha256: 'b'.repeat(64) })
      .mockResolvedValueOnce(baseDraft).mockRejectedValueOnce(new Error('Offline'));
    const initial = renderHook(() => useIntakeWorkbench('pack-1'), { wrapper });
    await waitFor(() => expect(initial.result.current.loadError).toMatch(/do not match/));
    expect(initial.result.current.ready).toBe(false);
    initial.unmount();

    const { result } = renderHook(() => useIntakeWorkbench('pack-1'), { wrapper });
    await waitFor(() => expect(result.current.ready).toBe(true));
    api.putIntakeDraft.mockResolvedValueOnce({ ...baseDraft, revision: 3, workflow_id: 'pack-2' });
    act(() => result.current.updateConfig({ threads: 32 }));
    await act(async () => { await expect(result.current.saveNow()).rejects.toBeInstanceOf(ApiError); });
    expect(result.current.saveState).toBe('conflict');
    await act(async () => { await result.current.loadServerDraft(); });
    expect(result.current.saveState).toBe('conflict');
    expect(result.current.state.config).toEqual({ threads: 32 });
    expect(result.current.draft?.workflow_id).toBe('pack-1');
    expect(result.current.issues[0].code).toBe('RELOAD_FAILED');
  });

  it('rejects dirty and detached Agent grants before they can write or validate the wrong revision', async () => {
    api.getWorkflowSchema.mockResolvedValue(schemaResponse);
    api.getIntakeDraft.mockResolvedValue(baseDraft);
    const { result, unmount } = renderHook(() => useIntakeWorkbench('pack-1'), { wrapper });
    await waitFor(() => expect(result.current.ready).toBe(true));
    const grant = result.current;
    const patch = {
      schema_version: 'intake-patch-v1' as const, proposal_id: 'patch', agent_id: 'local',
      draft_id: baseDraft.draft_id, contract_sha256: baseDraft.contract_sha256, base_revision: baseDraft.revision,
      commands: [{ type: 'set_cell' as const, row_id: 'row-1', column: 'sample', value: 'S2' }],
    };
    act(() => result.current.updateConfig({ threads: 32 }));
    await expect(grant.applyAgentPatch(patch)).rejects.toThrow(/Save the current draft/);
    await grant.submitReview('prepare');
    unmount();
    await expect(grant.applyAgentPatch(patch)).rejects.toThrow(/closed/);
    await expect(grant.saveNow()).rejects.toThrow(/closed/);
    expect(api.putIntakeDraft).not.toHaveBeenCalled();
    expect(api.validateWorkflow).not.toHaveBeenCalled();
  });

  it('checks the merged records against the workflow before any patch PUT', async () => {
    api.getWorkflowSchema.mockResolvedValue({
      ...schemaResponse,
      sample_schema: {
        ...schemaResponse.sample_schema, minItems: 1,
        items: {
          ...schemaResponse.sample_schema.items,
          properties: {
            ...schemaResponse.sample_schema.items.properties,
            score: { type: 'integer', minimum: 0 },
          },
          if: { properties: { sample: { const: 'S2' } } },
          then: { required: ['score'] },
        },
      },
    });
    api.getIntakeDraft.mockResolvedValue(baseDraft);
    const { result } = renderHook(() => useIntakeWorkbench('pack-1'), { wrapper });
    await waitFor(() => expect(result.current.ready).toBe(true));
    const rename = { type: 'set_cell' as const, row_id: 'row-1', column: 'sample', value: 'S2' };
    const score = { ...rename, column: 'score', value: '-1' };
    const patch = {
      schema_version: 'intake-patch-v1' as const, proposal_id: 'conditional', agent_id: 'offline-agent',
      draft_id: baseDraft.draft_id, base_revision: baseDraft.revision, contract_sha256: baseDraft.contract_sha256,
    };
    const apply = result.current.applyAgentPatch;
    await expect(apply({ ...patch, commands: [rename] })).rejects.toThrow(/required property 'score'/);
    await expect(apply({ ...patch, commands: [rename, score] })).rejects.toThrow(/score must be >= 0/);
    await expect(apply({ ...patch, commands: [{ type: 'remove_rows', row_ids: ['row-1'] }] }))
      .rejects.toThrow(/fewer than 1 items/);
    expect(api.putIntakeDraft).not.toHaveBeenCalled();
    expect(result.current.state.rows).toEqual(baseDraft.sample_rows);
    expect(result.current.saveState).toBe('saved');

    const fixed = { ...patch, commands: [rename, { ...score, value: '0' }] };
    api.putIntakeDraft.mockResolvedValueOnce({ ...baseDraft, revision: 3,
      sample_rows: [{ row_id: 'row-1', cells: { sample: 'S2', score: '0' } }] });
    await act(async () => { await result.current.applyAgentPatch(fixed); });
    expect(api.putIntakeDraft).toHaveBeenCalledTimes(1);
    expect(api.putIntakeDraft).toHaveBeenCalledWith('pack-1', fixed);
  });

  it('lets the server expand replacement pairs without approving an empty table or invalid settings', async () => {
    const { sample_schema } = schemaResponse;
    api.getWorkflowSchema.mockResolvedValue({ ...schemaResponse, sample_schema: {
      ...sample_schema, minItems: 1, items: { ...sample_schema.items, required: ['sample', 'fastq_1'],
        properties: { ...sample_schema.items.properties, fastq_1: { type: 'string' } } },
    } });
    api.getIntakeDraft.mockResolvedValue({ ...baseDraft, intake: { bindings: [{ id: 'file-old' }] },
      sample_rows: [{ row_id: 'row-1', cells: { sample: 'S1', fastq_1: 'file-old' } }] });
    const { result } = renderHook(() => useIntakeWorkbench('pack-1'), { wrapper });
    await waitFor(() => expect(result.current.ready).toBe(true));
    const remove = { type: 'remove_rows' as const, row_ids: ['row-1'] };
    const pair = { type: 'apply_pairing' as const, pairing_proposal_id: 'fresh', proposal_digest: 'd'.repeat(64) };
    const patch = {
      schema_version: 'intake-patch-v1' as const, proposal_id: 'replace', agent_id: 'local',
      draft_id: baseDraft.draft_id, contract_sha256: baseDraft.contract_sha256, base_revision: baseDraft.revision,
      commands: [remove, pair],
    };
    const { current } = result;
    const preview = (commands: unknown[]) => reviewAgentPatch({ ...patch, commands }, current.draft!, current.state, current.schema!);
    expect(preview([remove])).toMatchObject({ ok: false, code: 'PATCH_SCHEMA_INVALID' });
    expect(preview([{ type: 'set_config', path: ['threads'], value: 0 }, remove, pair]))
      .toMatchObject({ ok: false, code: 'PATCH_SCHEMA_INVALID' });
    expect(preview(patch.commands)).toMatchObject({ ok: true, diff: { removed: 1, total: null } });
    expect(api.putIntakeDraft).not.toHaveBeenCalled();
    const rows = [{ row_id: 'scan-fresh-0', cells: { sample: 'S2', fastq_1: 'file-new' } }];
    api.putIntakeDraft.mockResolvedValueOnce({ ...baseDraft, revision: 3, sample_rows: rows, intake: { bindings: [{ id: 'file-new' }] } });
    await act(async () => { await current.applyAgentPatch(patch); });
    expect(api.putIntakeDraft).toHaveBeenCalledTimes(1);
    expect(api.putIntakeDraft).toHaveBeenCalledWith('pack-1', patch);
    expect(result.current.state.rows).toEqual(rows);
  });

  it('rejects an old file copied to a replacement row but allows the original binding to stay in place', async () => {
    const { sample_schema } = schemaResponse;
    api.getWorkflowSchema.mockResolvedValue({ ...schemaResponse, sample_schema: {
      ...sample_schema, items: { ...sample_schema.items, properties: {
        ...sample_schema.items.properties, fastq_1: { type: 'string' },
      } },
    } });
    const cells = { sample: 'S1', fastq_1: 'file-old' };
    api.getIntakeDraft.mockResolvedValue({
      ...baseDraft, sample_rows: [{ row_id: 'row-1', cells }], intake: { bindings: [{ id: 'file-old' }] },
    });
    const { result } = renderHook(() => useIntakeWorkbench('pack-1'), { wrapper });
    await waitFor(() => expect(result.current.ready).toBe(true));
    const { current } = result;
    const patch = {
      schema_version: 'intake-patch-v1' as const, proposal_id: 'replace', agent_id: 'local',
      draft_id: baseDraft.draft_id, contract_sha256: baseDraft.contract_sha256, base_revision: baseDraft.revision,
      commands: [
        { type: 'remove_rows' as const, row_ids: ['row-1'] },
        { type: 'add_rows' as const, rows: [{ row_id: 'fresh', cells }] },
      ],
    };
    const preview = (commands: unknown[]) => reviewAgentPatch({ ...patch, commands }, current.draft!, current.state, current.schema!);
    expect(preview(patch.commands).ok).toBe(false);
    await expect(current.applyAgentPatch(patch)).rejects.toThrow(/reuses a file/);
    expect(api.putIntakeDraft).not.toHaveBeenCalled();
    expect(preview([...patch.commands, { type: 'set_cell', row_id: 'fresh', column: 'fastq_1', value: '' }]).ok).toBe(true);
    expect(preview([{ type: 'add_rows', rows: [{ row_id: 'fresh', cells: { sample: 'S2' } }] }]).ok).toBe(true);
  });

  it('preserves concurrent manual edits made while an approved patch PUT is in-flight', async () => {
    api.getWorkflowSchema.mockResolvedValue(schemaResponse);
    api.getIntakeDraft.mockResolvedValue(baseDraft);
    let release!: () => void;
    const gate = new Promise<void>((resolve) => { release = resolve; });
    api.putIntakeDraft
      .mockImplementationOnce(async () => {
        await gate;
        return { ...baseDraft, revision: 3, sample_rows: [{ row_id: 'row-1', cells: { sample: 'S2' } }] };
      })
      .mockResolvedValueOnce({ ...baseDraft, revision: 4, config: { threads: 16 }, sample_rows: [{ row_id: 'row-1', cells: { sample: 'S2' } }] });

    const { result } = renderHook(() => useIntakeWorkbench('pack-1'), { wrapper });
    await waitFor(() => expect(result.current.ready).toBe(true));

    const patch = {
      schema_version: 'intake-patch-v1' as const,
      proposal_id: 'prop-2',
      agent_id: 'offline-agent',
      draft_id: 'draft-1',
      base_revision: 2,
      contract_sha256: 'a'.repeat(64),
      commands: [{ type: 'set_cell' as const, row_id: 'row-1', column: 'sample', value: 'S2' }],
    };

    let patchPromise!: Promise<void>;
    act(() => {
      patchPromise = result.current.applyAgentPatch(patch);
    });
    await waitFor(() => expect(result.current.saveState).toBe('saving'));

    act(() => {
      result.current.updateConfig({ threads: 16 });
    });
    expect(result.current.state.config).toEqual({ threads: 16 });

    release();
    await act(async () => {
      await patchPromise;
    });

    expect(result.current.state.config).toEqual({ threads: 16 });
    expect(result.current.state.rows).toEqual([{ row_id: 'row-1', cells: { sample: 'S2' } }]);
    expect(result.current.saveState).toBe('dirty');

    await act(async () => {
      await result.current.saveNow();
    });
    expect(api.putIntakeDraft).toHaveBeenNthCalledWith(2, 'pack-1', expect.objectContaining({
      base_revision: 3,
      config: { threads: 16 },
      sample_rows: [{ row_id: 'row-1', cells: { sample: 'S2' } }],
    }));
    expect(result.current.saveState).toBe('saved');
  });

  it('blocks queued and manual saves while any editor has invalid text, even after a late success', async () => {
    api.getWorkflowSchema.mockResolvedValue(schemaResponse);
    api.getIntakeDraft.mockResolvedValue(baseDraft);
    let release!: () => void;
    const gate = new Promise<void>(resolve => { release = resolve; });
    api.putIntakeDraft.mockImplementationOnce(async () => {
      await gate;
      return { ...baseDraft, revision: 3, config: { threads: 17 } };
    }).mockResolvedValueOnce({ ...baseDraft, revision: 4, config: { threads: 42 } });

    const { result } = renderHook(() => useIntakeWorkbench('pack-1'), { wrapper });
    await waitFor(() => expect(result.current.ready).toBe(true));
    act(() => result.current.updateConfig({ threads: 17 }));
    const save = result.current.saveNow;
    let first!: Promise<unknown>;
    await act(async () => { first = save(); });
    expect(result.current.saveState).toBe('saving');
    const queued = save();
    act(() => {
      result.current.updateConfig({ threads: 900719925474099 });
      result.current.setInvalidInput('yaml', { text: 'threads: 9007199254740993', message: 'Unsafe' });
      result.current.setInvalidInput('options_scale', { text: '1e-400', message: 'Unsafe' });
    });
    await act(async () => {
      release();
      await first;
      await expect(queued).rejects.toThrow(/Correct/);
    });
    expect(result.current.draft?.revision).toBe(3);
    expect(result.current.saveState).toBe('invalid');
    expect(result.current.invalidInputs.get('yaml')?.text).toBe('threads: 9007199254740993');
    act(() => {
      result.current.setInvalidInput('yaml');
      result.current.updateConfig({ threads: 42 });
    });
    await act(async () => {
      await expect(save()).rejects.toThrow(/Correct/);
      await result.current.submitReview('prepare');
    });
    expect(api.validateWorkflow).not.toHaveBeenCalled();
    expect(api.putIntakeDraft).toHaveBeenCalledTimes(1);
    act(() => result.current.setInvalidInput('options_scale'));
    await act(async () => { await save(); });
    expect(api.putIntakeDraft).toHaveBeenNthCalledWith(2, 'pack-1', expect.objectContaining({
      base_revision: 3, config: { threads: 42 },
    }));
    expect(result.current.saveState).toBe('saved');
  });

  it('rejects unsafe config and options even when a caller bypasses the input widgets', async () => {
    api.getWorkflowSchema.mockResolvedValue(schemaResponse);
    api.getIntakeDraft.mockResolvedValue(baseDraft);
    const { result } = renderHook(() => useIntakeWorkbench('pack-1'), { wrapper });
    await waitFor(() => expect(result.current.ready).toBe(true));
    for (const change of [{ config: { threads: 2 ** 53 } }, { options: { nested: [Infinity] } }]) {
      await act(async () => {
        await expect(result.current.saveNow({ ...result.current.state, ...change })).rejects.toThrow(/Correct/);
      });
      expect(result.current.saveState).toBe('invalid');
    }
    expect(api.putIntakeDraft).not.toHaveBeenCalled();
  });

  it('keeps conflict priority over invalid text and resets both only on explicit server reload', async () => {
    api.getWorkflowSchema.mockResolvedValue(schemaResponse);
    api.getIntakeDraft.mockResolvedValueOnce(baseDraft).mockResolvedValueOnce({ ...baseDraft, revision: 3 });
    let reject!: (error: Error) => void;
    api.putIntakeDraft.mockImplementationOnce(() => new Promise((_, fail) => { reject = fail; }));
    const { result } = renderHook(() => useIntakeWorkbench('pack-1'), { wrapper });
    await waitFor(() => expect(result.current.ready).toBe(true));
    let first!: Promise<unknown>;
    await act(async () => { first = result.current.saveNow(); });
    act(() => result.current.setInvalidInput('root_threads', { text: '1e-400', message: 'Unsafe' }));
    await act(async () => {
      reject(new ApiError(409, 'REVISION_CONFLICT', 'Changed'));
      await expect(first).rejects.toBeInstanceOf(ApiError);
    });
    expect(result.current.saveState).toBe('conflict');
    await expect(result.current.saveNow()).rejects.toBeInstanceOf(ApiError);
    expect(api.putIntakeDraft).toHaveBeenCalledTimes(1);
    await act(async () => { await result.current.loadServerDraft(); });
    expect(result.current.invalidInputs.size).toBe(0);
    expect(result.current.saveState).toBe('saved');
  });

  it('drops a superseded preparation and cancels another on edit before autosave', async () => {
    api.getWorkflowSchema.mockResolvedValue(schemaResponse);
    api.getIntakeDraft.mockResolvedValue(baseDraft);

    let resolveFirst!: (val: unknown) => void;
    let resolveSecond!: (val: unknown) => void;
    let resolveThird!: (val: unknown) => void;
    api.validateWorkflow
      .mockImplementationOnce(() => new Promise((resolve) => { resolveFirst = resolve; }))
      .mockImplementationOnce(() => new Promise((resolve) => { resolveSecond = resolve; }))
      .mockImplementationOnce(() => new Promise((resolve) => { resolveThird = resolve; }));

    const { result } = renderHook(() => useIntakeWorkbench('pack-1'), { wrapper });
    await waitFor(() => expect(result.current.ready).toBe(true));

    let firstPromise!: Promise<void>;
    let secondPromise!: Promise<void>;
    act(() => {
      firstPromise = result.current.submitReview('prepare');
      secondPromise = result.current.submitReview('preview');
    });

    await act(async () => {
      resolveSecond({ valid: false, issues: [{ code: 'NEWER_ERR', message: 'Newer validation issue', severity: 'error', path: 'config.threads', source: 'validate', hint: null }], snapshot_id: null, snapshot_sha256: null });
      await secondPromise;
    });
    expect(result.current.validation?.valid).toBe(false);
    expect(result.current.issues.map((item) => item.code)).toEqual(['NEWER_ERR']);

    // Older first request resolves AFTER newer second request: MUST be dropped!
    await act(async () => {
      resolveFirst({ valid: true, issues: [], snapshot_id: 'stale-snap', snapshot_sha256: 'b'.repeat(64) });
      await firstPromise;
    });
    expect(result.current.validation?.snapshot_id).toBeNull();
    expect(result.current.issues.map((item) => item.code)).toEqual(['NEWER_ERR']);
    expect(api.createRun).not.toHaveBeenCalled();

    // Local edit while a third validation is in-flight invalidates the in-flight response.
    let thirdPromise!: Promise<void>;
    act(() => {
      thirdPromise = result.current.submitReview('prepare');
    });
    act(() => {
      result.current.updateConfig({ threads: 16 });
    });
    await act(async () => {
      resolveThird({ valid: true, issues: [], snapshot_id: 'snap-before-edit', snapshot_sha256: 'c'.repeat(64) });
      await thirdPromise;
    });
    expect(result.current.validation).toBeNull();
    expect(result.current.validating).toBe(false);
    expect(result.current.state.config).toEqual({ threads: 16 });
    expect(result.current.saveState).toBe('dirty');
    expect(api.putIntakeDraft).not.toHaveBeenCalled();
    expect(api.createRun).not.toHaveBeenCalled();
  });

  it('persists continuous sample typing and live Fill down across 96 rows and reads back the saved draft', async () => {
    vi.spyOn(HTMLElement.prototype, 'getBoundingClientRect').mockReturnValue({
      width: 1_280, height: 416, top: 0, left: 0, right: 1_280, bottom: 416, x: 0, y: 0,
      toJSON: () => ({}),
    });
    vi.spyOn(HTMLElement.prototype, 'offsetHeight', 'get').mockReturnValue(416);
    vi.spyOn(HTMLElement.prototype, 'offsetWidth', 'get').mockReturnValue(1_280);
    HTMLElement.prototype.scrollTo = function (options?: ScrollToOptions | number, y?: number) {
      const top = typeof options === 'number' ? (y ?? 0) : (options?.top ?? 0);
      Object.defineProperty(this, 'scrollTop', { value: top, configurable: true, writable: true });
      this.dispatchEvent(new Event('scroll'));
    };

    const sampleCountSchema = {
      ...schemaResponse,
      sample_schema: {
        $schema: 'https://json-schema.org/draft/2020-12/schema',
        type: 'array',
        items: {
          type: 'object',
          required: ['sample', 'fragments'],
          additionalProperties: false,
          properties: {
            sample: { type: 'string', minLength: 1 },
            fragments: { type: 'integer', minimum: 1 },
          },
        },
      },
    };

    let serverDraft = {
      ...baseDraft,
      workflow_id: 'sample-count',
      pack_id: 'sample-count',
      revision: 1,
      sample_rows: Array.from({ length: 96 }, (_, idx) => ({
        row_id: `row-${String(idx + 1).padStart(3, '0')}`,
        cells: { sample: `S${String(idx + 1).padStart(3, '0')}`, fragments: '12' },
      })),
    };

    api.getWorkflowSchema.mockResolvedValue(sampleCountSchema);
    api.getIntakeDraft.mockImplementation(async () => ({
      ...serverDraft,
      sample_rows: serverDraft.sample_rows.map((r) => ({ row_id: r.row_id, cells: { ...r.cells } })),
    }));
    api.putIntakeDraft.mockImplementation(async (_wf: string, body: { sample_rows: typeof serverDraft.sample_rows; base_revision: number }) => {
      serverDraft = {
        ...serverDraft,
        revision: body.base_revision + 1,
        sample_rows: body.sample_rows.map((r) => ({ row_id: r.row_id, cells: { ...r.cells } })),
      };
      return {
        ...serverDraft,
        sample_rows: serverDraft.sample_rows.map((r) => ({ row_id: r.row_id, cells: { ...r.cells } })),
      };
    });

    function SampleWorkbenchHarness() {
      const workbench = useIntakeWorkbench('sample-count');
      if (!workbench.ready || !workbench.schema) return <p>loading</p>;
      return (
        <SampleTable
          rows={workbench.state.rows}
          columns={workbench.schema.sampleColumns}
          onEdit={(edit) => workbench.update({ type: 'set_cell', ...edit })}
          onAdd={() => undefined}
          onRemove={(rowIds) => workbench.update({ type: 'remove_rows', row_ids: rowIds })}
          onFillDown={(rowIds, column, value) =>
            workbench.updateMany(rowIds.map((row_id) => ({ type: 'set_cell' as const, row_id, column, value })))
          }
        />
      );
    }

    const user = userEvent.setup();
    const { unmount } = render(
      <TestProviders route="/author/sample-count">
        <SampleWorkbenchHarness />
      </TestProviders>,
    );

    const cell = await screen.findByLabelText('Sample S001 fragments') as HTMLInputElement;
    expect(cell).toHaveValue('12');

    await user.click(cell);
    cell.setSelectionRange(2, 2);
    await user.type(cell, '345');

    expect(screen.getByLabelText('Sample S001 fragments')).toBe(cell);
    expect(cell).toHaveFocus();
    expect(cell).toHaveValue('12345');

    await user.click(screen.getByRole('button', { name: 'Fill down' }));
    const dialog = screen.getByRole('dialog');
    expect(dialog).toHaveTextContent('12345');
    await user.click(screen.getByRole('button', { name: 'Apply to 96 row(s)' }));

    // Wait for debounced PUT autosave to persist all 96 rows to the server draft.
    await waitFor(
      () => {
        expect(api.putIntakeDraft).toHaveBeenCalled();
        expect(serverDraft.sample_rows).toHaveLength(96);
        expect(serverDraft.sample_rows.every((r) => r.cells.fragments === '12345')).toBe(true);
      },
      { timeout: 3_000 },
    );

    // Remount fresh workbench and read back from server API.
    unmount();
    render(
      <TestProviders route="/author/sample-count">
        <SampleWorkbenchHarness />
      </TestProviders>,
    );
    expect(await screen.findByLabelText('Sample S001 fragments')).toHaveValue('12345');
    expect(screen.getByLabelText('Sample S002 fragments')).toHaveValue('12345');
  });

  it('applies sealed pairing first and saves completion values onto empty cells without breaking pairing_confirmation', async () => {
    const bulkSchema = {
      ...schemaResponse,
      sample_schema: {
        $schema: 'https://json-schema.org/draft/2020-12/schema',
        type: 'array',
        minItems: 1,
        items: {
          type: 'object',
          required: ['sample_id', 'fastq_1', 'strandedness', 'library_id', 'lane_id', 'layout', 'reference_id'],
          additionalProperties: false,
          properties: {
            sample_id: { type: 'string', pattern: '^[A-Za-z0-9_. -]{1,255}$' },
            fastq_1: { type: 'string', minLength: 1 },
            fastq_2: { type: 'string', anyOf: [{ type: 'string', minLength: 1 }, { const: '' }] },
            strandedness: { type: 'string', enum: ['forward', 'reverse', 'unstranded', 'auto'] },
            library_id: { type: 'string', pattern: '^[A-Za-z0-9][A-Za-z0-9_.-]{0,127}$' },
            lane_id: { type: 'string', pattern: '^[A-Za-z0-9][A-Za-z0-9_.-]{0,127}$' },
            layout: { type: 'string', enum: ['SE', 'PE'] },
            reference_id: { type: 'string', pattern: '^[A-Za-z0-9][A-Za-z0-9_.-]{0,127}$' },
          },
        },
      },
    };
    const emptyDraft = {
      ...baseDraft,
      revision: 0,
      sample_rows: [],
      intake: {},
      pairing_confirmation: null,
    };
    const confirmation = {
      scan_id: 'scan-1',
      pairing_proposal_id: 'prop-1',
      confirmed_at: '2026-12-18T10:00:00Z',
      proposal_digest: 'd'.repeat(64),
    };
    api.getWorkflowSchema.mockResolvedValueOnce(bulkSchema);
    api.getIntakeDraft.mockResolvedValueOnce(emptyDraft);
    api.putIntakeDraft
      .mockResolvedValueOnce({
        ...emptyDraft,
        revision: 1,
        sample_rows: [{
          row_id: 'scan-prop-1-0',
          cells: { sample_id: 'S1', fastq_1: 'f1', fastq_2: 'f2', layout: 'PE' },
        }],
        intake: {
          bindings: [
            { id: 'f1', kind: 'local', relative_path: 'S1_R1.fastq.gz' },
            { id: 'f2', kind: 'local', relative_path: 'S1_R2.fastq.gz' },
          ],
        },
        pairing_confirmation: confirmation,
      })
      .mockImplementationOnce(async (_wf, body) => ({
        ...emptyDraft,
        revision: 2,
        config: body.config,
        options: body.options,
        sample_rows: body.sample_rows,
        intake: {
          bindings: [
            { id: 'f1', kind: 'local', relative_path: 'S1_R1.fastq.gz' },
            { id: 'f2', kind: 'local', relative_path: 'S1_R2.fastq.gz' },
          ],
        },
        pairing_confirmation: confirmation,
      }));

    const { result } = renderHook(() => useIntakeWorkbench('pack-1'), { wrapper });
    await waitFor(() => expect(result.current.ready).toBe(true));

    await act(async () => {
      await result.current.applyPairing(
        {
          proposal_id: 'prop-1',
          proposal_digest: 'd'.repeat(64),
          draft_id: emptyDraft.draft_id,
          contract_sha256: emptyDraft.contract_sha256,
          base_revision: 0,
        },
        {
          library_id: 'local-lib-1',
          lane_id: 'local-lane-1',
          reference_id: 'GRCh38-v1',
          strandedness: 'auto',
          sample_id: 'SHOULD_NOT_OVERWRITE',
        },
      );
    });

    expect(api.putIntakeDraft).toHaveBeenCalledTimes(2);
    expect(api.putIntakeDraft.mock.calls[0][1]).toMatchObject({
      base_revision: 0,
      commands: [{ type: 'apply_pairing', pairing_proposal_id: 'prop-1', proposal_digest: 'd'.repeat(64) }],
    });
    expect(api.putIntakeDraft.mock.calls[1][1]).toMatchObject({
      base_revision: 1,
      sample_rows: [{
        row_id: 'scan-prop-1-0',
        cells: {
          sample_id: 'S1',
          fastq_1: 'f1',
          fastq_2: 'f2',
          layout: 'PE',
          library_id: 'local-lib-1',
          lane_id: 'local-lane-1',
          reference_id: 'GRCh38-v1',
          strandedness: 'auto',
        },
      }],
    });
    expect(api.putIntakeDraft.mock.calls[1][1]).not.toHaveProperty('commands');
    expect(result.current.saveState).toBe('saved');
    expect(result.current.state.pairing_confirmation).toEqual(confirmation);

    // Subsequent edit of strandedness preserves pairing_confirmation locally too.
    act(() => {
      result.current.update({ type: 'set_cell', row_id: 'scan-prop-1-0', column: 'strandedness', value: 'reverse' });
    });
    expect(result.current.state.pairing_confirmation).toEqual(confirmation);
  });
});
