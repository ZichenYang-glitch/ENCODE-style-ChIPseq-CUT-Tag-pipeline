import { act, render, renderHook, screen, waitFor } from '@testing-library/react';
import userEvent from '@testing-library/user-event';
import type { ReactNode } from 'react';
import { describe, expect, it, vi, beforeEach } from 'vitest';
import { ApiError } from '../../../api/fetcher';
import { SampleTable } from '../samples/SampleTable';
import { TestProviders } from '../../../test/test-utils';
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

describe('useIntakeWorkbench contract alignment and conflict freeze', () => {
  beforeEach(() => {
    vi.clearAllMocks();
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
      await result.current.validate('issue_snapshot');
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

  it('drops stale out-of-order validate() responses and invalidates in-flight validation on local edit', async () => {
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
      firstPromise = result.current.validate('issue_snapshot');
      secondPromise = result.current.validate('shadow');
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

    // Local edit while a third validation is in-flight invalidates the in-flight response.
    let thirdPromise!: Promise<void>;
    act(() => {
      thirdPromise = result.current.validate('issue_snapshot');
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
});
