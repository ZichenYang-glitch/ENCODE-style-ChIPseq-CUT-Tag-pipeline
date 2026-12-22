import { onlineManager, QueryClientProvider } from '@tanstack/react-query';
import { act, cleanup, fireEvent, render, screen, waitFor, within } from '@testing-library/react';
import userEvent from '@testing-library/user-event';
import { createMemoryRouter, RouterProvider } from 'react-router-dom';
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { parse } from 'yaml';
import { ApiError } from '../../api/fetcher';
import { AgentProvider, useAgentContext } from '../../app/agent-context';
import { ThemeProvider } from '../../app/theme';
import { PLATFORM_AUTHORING_LIMITS, SUPPORTED_SCHEMA_DIALECT } from '../../contracts/schemaContract';
import { createTestQueryClient } from '../../test/test-utils';
import { NewRunPage } from './new-run';

const api = vi.hoisted(() => ({
  getWorkflowSchema: vi.fn(), getIntakeDraft: vi.fn(), putIntakeDraft: vi.fn(),
  validateWorkflow: vi.fn(), createRun: vi.fn(), listCompatibleReferenceProfiles: vi.fn(),
}));
vi.mock('../../api/generated/workflows/workflows', () => api);
const runs = vi.hoisted(() => ({ triggerPreflight: vi.fn() }));
vi.mock('../../api/generated/runs/runs', () => runs);
const scans = vi.hoisted(() => ({ listIntakeScanRoots: vi.fn(), createIntakeScan: vi.fn() }));
vi.mock('../../api/generated/intake/intake', () => scans);
vi.mock('../../features/authoring/config/ConfigYamlEditor', () => ({
  default: ({ value, readOnly, onChange }: { value: string; readOnly: boolean; onChange: (text: string) => void }) =>
    <textarea aria-label="Config YAML editor" value={value} readOnly={readOnly}
      onChange={event => onChange(event.target.value)} />,
}));

const rows = [
  { row_id: 'r1', cells: { sample_id: '001', lane_id: 'L1', mode: 'basic' } },
  { row_id: 'r2', cells: { sample_id: '001', lane_id: 'L2', mode: 'extended', score: '0' } },
  { row_id: 'r3', cells: { sample_id: '1', lane_id: 'L3', mode: 'basic' } },
];
const schema = {
  schema_version: '1.0.0', schema_dialect: SUPPORTED_SCHEMA_DIALECT, contract_sha256: 'a'.repeat(64),
  coverage: { config: 'complete', samples: 'complete', options: 'complete' },
  authoring_modes: { config: ['schema_form', 'yaml'], samples: ['tsv_upload', 'inline_table'], options: ['schema_form'] },
  input_modes: { config: ['object'], samples: ['inline_rows'], options: ['object'] },
  limits: PLATFORM_AUTHORING_LIMITS,
  config_schema: { $schema: SUPPORTED_SCHEMA_DIALECT, type: 'object', properties: { threads: { type: 'integer', default: 8 } } },
  option_schema: { $schema: SUPPORTED_SCHEMA_DIALECT, type: 'object', properties: { audited: { type: 'boolean', default: false } } },
  sample_schema: {
    $schema: SUPPORTED_SCHEMA_DIALECT, type: 'array', minItems: 1,
    items: {
      type: 'object', title: 'lane', required: ['sample_id', 'lane_id', 'mode'], additionalProperties: false,
      properties: {
        sample_id: { type: 'string', minLength: 1 }, lane_id: { type: 'string' },
        mode: { type: 'string', enum: ['basic', 'extended'] }, score: { type: 'integer' },
      },
      if: { properties: { mode: { const: 'extended' } } }, then: { required: ['score'] },
    },
  },
};
const draft = {
  schema_version: 'intake-draft-workbench-v1', draft_id: 'd1', workflow_id: 'one', pack_id: 'one',
  revision: 2, contract_sha256: schema.contract_sha256, config: { threads: 16 }, options: { audited: false },
  sample_rows: rows, intake: {}, pairing_confirmation: null,
};
const checked = { valid: true, issues: [], snapshot_id: 'id', snapshot_sha256: 'c'.repeat(64) };
const created = { run: { run_id: 'first', workflow_id: 'one', state: 'created', revision: 1 } };
const button = (name: string) => screen.getByRole('button', { name });
const tsv = 'sample_id\tlane_id\tmode\nS4\tL4\tbasic';
const pasteTable = (value: string) => fireEvent.change(screen.getByLabelText('Table with header'), { target: { value } });
function GrantProbe() {
  const { grant } = useAgentContext();
  if (grant?.kind !== 'draft') return null;
  return <button onClick={() => grant.focusCell?.('r2', 'score')}>Locate in {grant.draft_id}</button>;
}
function mount() {
  const router = createMemoryRouter([
    { path: '/workflows/:workflowId/new-run', element: <NewRunPage /> },
    { path: '/runs/:runId', element: <p>Run opened</p> },
  ], { initialEntries: ['/workflows/one/new-run'] });
  render(
    <QueryClientProvider client={createTestQueryClient()}>
      <ThemeProvider>
        <AgentProvider><RouterProvider router={router} /><GrantProbe /></AgentProvider>
      </ThemeProvider>
    </QueryClientProvider>,
  );
  return router;
}

beforeEach(() => {
  vi.resetAllMocks();
  onlineManager.setOnline(true);
  api.getWorkflowSchema.mockResolvedValue(schema);
  api.getIntakeDraft.mockResolvedValue(draft);
  vi.spyOn(HTMLElement.prototype, 'offsetHeight', 'get').mockReturnValue(416);
  vi.spyOn(HTMLElement.prototype, 'offsetWidth', 'get').mockReturnValue(1280);
});
afterEach(() => { vi.restoreAllMocks(); });

describe('pairing confirmation on a saved draft', () => {
  it('checks the expanded draft size before confirming reuse of annotated files', async () => {
    const user = userEvent.setup();
    api.getWorkflowSchema.mockResolvedValue({ ...schema, limits: { ...schema.limits, max_request_bytes: 1200 } });
    const cells = { sample_id: 'S4', lane_id: 'L4', mode: 'basic' };
    const annotations = { display_name: 'X'.repeat(240), condition: '组'.repeat(240) };
    const hit = { run_id: 'previous', record: 1, has_files: true, cells, annotations, created_at: '2026-12-22T12:00:00Z' };
    scans.createIntakeScan.mockResolvedValueOnce({ has_runs: true, saved_samples: [hit] })
      .mockResolvedValueOnce({ pairing_proposal: {
        draft_id: draft.draft_id, contract_sha256: draft.contract_sha256, base_revision: draft.revision,
        proposal_id: 'p1', issues: [], entries: [{ operation: 'add', cells, annotations }],
      } });
    mount();
    await user.click(await screen.findByRole('button', { name: 'Reuse samples' }));
    await user.click(await screen.findByRole('checkbox', { name: /S4/ }));
    await user.click(button('Review selection'));
    expect(await screen.findByText(/exceed the draft size limit/)).toBeVisible();
    expect(screen.queryByRole('button', { name: 'Confirm and append' })).toBeNull();
    expect(api.putIntakeDraft).not.toHaveBeenCalled();
  });

  it.each(['batch/A_R1.fq', 'batch/A_R1.txt'])('checks %s locally but sends only the saved handle for review', async (path) => {
    const user = userEvent.setup();
    const { sample_schema: samples } = schema;
    api.getWorkflowSchema.mockResolvedValue({
      ...schema, sample_schema: { ...samples, items: { ...samples.items, properties: {
        ...samples.items.properties, fastq_1: { type: 'string', pattern: '\\.fq$' },
      } } },
    });
    const cells = { ...rows[0].cells, fastq_1: 'file-bound' };
    api.getIntakeDraft.mockResolvedValue({
      ...draft, sample_rows: [{ row_id: 'r1', cells }],
      pairing_confirmation: { scan_id: 'scan' },
      intake: { bindings: [{ id: 'file-bound', kind: 'local', relative_path: path }] },
    });
    // Even an unexpected snapshot in a shadow response cannot authorize creation.
    api.validateWorkflow.mockResolvedValueOnce({ ...checked, snapshot_id: 'preview' }).mockResolvedValueOnce(checked);
    api.createRun.mockResolvedValueOnce(created);
    mount();
    await user.click(await screen.findByRole('button', { name: 'Review' }));
    expect(screen.getByRole('cell', { name: path })).toBeVisible();
    await user.click(screen.getByText('Check without saving a copy'));
    if (path.endsWith('.txt')) {
      expect(button('Prepare run')).toBeDisabled();
      expect(button('Check only')).toBeDisabled();
      expect(api.validateWorkflow).not.toHaveBeenCalled();
      expect(api.createRun).not.toHaveBeenCalled();
      return;
    }
    await user.click(button('Check only'));
    expect(await screen.findByText('Check passed · No copy saved')).toBeVisible();
    expect(screen.queryByText('Checked input details')).toBeNull();
    expect(api.validateWorkflow).toHaveBeenCalledTimes(1);
    expect(api.validateWorkflow).toHaveBeenCalledWith('one', expect.objectContaining({ samples: [cells], mode: 'shadow' }));
    expect(api.createRun).not.toHaveBeenCalled();
    await user.click(button('Prepare run'));
    await screen.findByText('Run opened');
    expect(api.validateWorkflow).toHaveBeenCalledTimes(2);
    expect(api.validateWorkflow).toHaveBeenLastCalledWith('one', expect.objectContaining({ samples: [cells], mode: 'issue_snapshot' }));
    expect(api.createRun).toHaveBeenCalledTimes(1);
    expect(api.createRun).toHaveBeenCalledWith('one', { snapshot_id: 'id', snapshot_sha256: checked.snapshot_sha256, create_key: expect.any(String) });
    expect(runs.triggerPreflight).toHaveBeenCalledTimes(1);
    expect(runs.triggerPreflight).toHaveBeenCalledWith('first', { expected_run_revision: 1 });
  });

  it('can review paths beyond the first 100 saved records in draft order', async () => {
    const user = userEvent.setup();
    const { sample_schema: samples } = schema;
    api.getWorkflowSchema.mockResolvedValue({
      ...schema, sample_schema: { ...samples, items: { ...samples.items, properties: {
        ...samples.items.properties, fastq_1: { type: 'string' },
      } } },
    });
    const bindings = Array.from({ length: 101 }, (_, i) => ({
      id: 'file-' + i, kind: 'local', relative_path: 'batch/S' + i + '.fq',
    }));
    api.getIntakeDraft.mockResolvedValue({
      ...draft, intake: { bindings }, pairing_confirmation: { scan_id: 'scan' },
      sample_rows: bindings.map(({ id }, i) => ({
        row_id: 'row-' + i, cells: { ...rows[0].cells, sample_id: 'S' + i, fastq_1: id },
      })),
    });
    mount();
    await user.click(await screen.findByRole('button', { name: 'Review' }));
    expect(button('Previous page')).toBeDisabled();
    await user.click(button('Next page'));
    expect(screen.getByRole('cell', { name: 'batch/S100.fq' }).closest('tr')).toHaveTextContent(/^101S100/);
    expect(button('Next page')).toBeDisabled();
    await user.click(button('Previous page'));
    expect(screen.getByText('batch/S0.fq')).toBeVisible();
  });

  async function scanPairs(user: ReturnType<typeof userEvent.setup>) {
    scans.listIntakeScanRoots.mockResolvedValue({ roots: [{ root_id: 'input', display_name: 'Inputs' }] });
    for (const id of ['first', 'second']) {
      scans.createIntakeScan.mockResolvedValueOnce({
        scan_id: id, files: [], next_cursor: null, pairing_proposal: {
          schema_version: 'pairing-proposal-v1',
          scan_id: id, draft_id: draft.draft_id, base_revision: 2, contract_sha256: draft.contract_sha256,
          proposal_id: id, proposal_digest: (id === 'first' ? 'b' : 'c').repeat(64), issues: [],
          entries: [{ operation: 'replace', row_id: 'r2', cells: { ...rows[1].cells, score: '37' } }],
        },
      });
    }
    await user.click(await screen.findByRole('button', { name: 'Scan files & confirm pairs' }));
    await user.selectOptions(screen.getByLabelText('Controlled intake root'), await screen.findByRole('option', { name: 'Inputs' }));
    await user.click(button('Scan & Propose Pairs'));
    await screen.findByRole('button', { name: 'Apply Confirmed Pairs' });
  }

  async function submitFirstProposal() {
    const user = userEvent.setup();
    api.getIntakeDraft.mockResolvedValue({ ...draft, intake: { bindings: [{ id: 'file-1' }] } });
    mount();
    await scanPairs(user);
    await user.click(button('Apply Confirmed Pairs'));
    return user;
  }

  async function interruptPairing(error: Error) {
    const user = userEvent.setup();
    api.getIntakeDraft.mockResolvedValue({ ...draft, pairing_confirmation: { scan_id: 'previous' } });
    api.validateWorkflow.mockResolvedValueOnce(checked);
    api.createRun.mockRejectedValueOnce(new TypeError('Lost run receipt'));
    api.putIntakeDraft.mockRejectedValueOnce(error);
    mount();
    await user.click(await screen.findByRole('button', { name: 'Review' }));
    await user.click(button('Prepare run'));
    expect(await screen.findByRole('button', { name: 'Retry preparation' })).toBeEnabled();
    await user.click(button('Inputs'));
    await scanPairs(user);
    await user.click(button('Review'));
    expect(button('Retry preparation')).toBeDisabled();
    await user.click(button('Check pairs'));
    await user.click(button('Apply Confirmed Pairs'));
    expect(await screen.findByRole('link', { name: 'Check Runs first' })).toBeVisible();
    expect(screen.queryByText('Retry save')).toBeNull();
    expect(screen.queryByText('Apply Confirmed Pairs')).toBeNull();
    await user.click(button('Review'));
    expect(button('Prepare run')).toBeDisabled();
    expect(api.getIntakeDraft).toHaveBeenCalledTimes(1);
    return user;
  }

  it('restores the original retry after checking an interrupted pairing at the same revision', async () => {
    const user = await interruptPairing(new TypeError('Connection reset'));
    api.getIntakeDraft.mockRejectedValueOnce(new TypeError('Offline'));
    await user.click(button('Check draft revision'));
    expect(button('Prepare run')).toBeDisabled();
    expect(screen.queryByText('Retry save')).toBeNull();
    await user.click(button('Retry check'));
    expect(await screen.findByRole('button', { name: 'Retry preparation' })).toBeEnabled();
    expect(api.createRun).toHaveBeenCalledTimes(1);
    api.createRun.mockResolvedValueOnce({ run: { ...created.run, state: 'planned' } });
    await user.click(button('Retry preparation'));
    await screen.findByText('Run opened');
    expect(api.createRun).toHaveBeenCalledTimes(2);
    expect(api.createRun.mock.calls[1]).toEqual(api.createRun.mock.calls[0]);
    expect(api.validateWorkflow).toHaveBeenCalledTimes(1);
    expect(api.putIntakeDraft).toHaveBeenCalledTimes(1);
  });

  it('freezes an interrupted pairing when the draft has advanced', async () => {
    const user = await interruptPairing(new ApiError(504, 'TIMEOUT', 'Gateway timeout'));
    api.getIntakeDraft.mockResolvedValue({ ...draft, revision: 3, pairing_confirmation: { scan_id: 'first' } });
    await user.click(button('Check draft revision'));
    expect(await screen.findByText('Draft conflict · revision 2')).toBeVisible();
    expect(button('Prepare run')).toBeDisabled();
    await user.click(button('Load server draft'));
    await screen.findByText('Draft saved · revision 3');
    expect(button('Prepare run')).toBeEnabled();
    expect(api.putIntakeDraft).toHaveBeenCalledTimes(1);
    expect(api.createRun).toHaveBeenCalledTimes(1);
  });

  it('discards a rejected proposal and rescans at the saved revision without a blank retry', async () => {
    api.putIntakeDraft.mockRejectedValueOnce(new ApiError(422, 'INVALID_REQUEST', 'Rejected'))
      .mockResolvedValueOnce({ ...draft, revision: 3 });
    const user = await submitFirstProposal();
    expect(await screen.findByText(/Pairing could not be confirmed/)).toBeVisible();
    expect(screen.getByText('Draft saved · revision 2')).toBeVisible();
    expect(screen.queryByText('Retry save')).toBeNull();
    expect(screen.queryByText('Check pairs')).toBeNull();
    expect(screen.queryByText('Apply Confirmed Pairs')).toBeNull();
    expect(button('Scan & Propose Pairs')).toBeEnabled();
    await user.click(button('Scan & Propose Pairs'));
    const confirm = await screen.findByRole('button', { name: 'Apply Confirmed Pairs' });
    expect(scans.createIntakeScan.mock.calls.map(([body]) => body.base_revision)).toEqual([2, 2]);
    expect(api.putIntakeDraft).toHaveBeenCalledTimes(1);
    await user.click(confirm);
    await screen.findByText('Draft saved · revision 3');
    expect(api.putIntakeDraft).toHaveBeenCalledTimes(2);
    expect(api.putIntakeDraft.mock.calls[1][1]).toMatchObject({
      base_revision: 2, sample_rows: rows,
      commands: [{ type: 'apply_pairing', pairing_proposal_id: 'second', proposal_digest: 'c'.repeat(64) }],
    });
  });

  it.each([
    new ApiError(422, 'INVALID_REQUEST', 'Rejected'), new TypeError('Lost reply'),
  ])('retries only the manual edit made during pairing confirmation (%s)', async failure => {
    let reject!: (error: Error) => void;
    api.putIntakeDraft.mockImplementationOnce(() => new Promise((_, fail) => { reject = fail; }))
      .mockResolvedValueOnce({ ...draft, config: { threads: 37 }, revision: 3 });
    const user = await submitFirstProposal();
    await user.click(button('Workflow settings'));
    const threads = await screen.findByRole('spinbutton');
    fireEvent.input(threads, { target: { value: '37' } });
    await act(async () => reject(failure));
    expect(threads).toHaveValue(37);
    expect(button('Scan & Propose Pairs')).toBeDisabled();
    if (failure instanceof TypeError) expect(screen.getByText(/confirm whether your draft was saved/i)).toBeVisible();
    await user.click(button('Retry save'));
    await screen.findByText('Draft saved · revision 3');
    expect(api.putIntakeDraft.mock.calls[1][1]).toMatchObject({ base_revision: 2, config: { threads: 37 } });
    expect(api.putIntakeDraft.mock.calls[1][1]).not.toHaveProperty('commands');
  });

  it('keeps pairing frozen on a revision conflict', async () => {
    api.putIntakeDraft.mockRejectedValueOnce(new ApiError(409, 'REVISION_CONFLICT', 'Stale revision'));
    await submitFirstProposal();
    expect(await screen.findByText('Draft conflict · revision 2')).toBeVisible();
    expect(button('Scan & Propose Pairs')).toBeDisabled();
    expect(button('Apply Confirmed Pairs')).toBeDisabled();
    expect(button('Load server draft')).toBeEnabled();
    expect(screen.queryByText('Retry save')).toBeNull();
  });
});

describe('imported proposal receipts', () => {
  async function applyProposal() {
    const user = userEvent.setup();
    api.validateWorkflow.mockResolvedValueOnce(checked);
    api.createRun.mockRejectedValueOnce(new TypeError('Lost reply'));
    mount();
    await user.click(await screen.findByRole('button', { name: 'Review' }));
    await user.click(button('Prepare run'));
    await screen.findByRole('button', { name: 'Retry preparation' });
    await user.click(button('Import proposal'));
    fireEvent.change(await screen.findByLabelText('Proposal JSON'), { target: { value: JSON.stringify({
      schema_version: 'intake-patch-v1', proposal_id: 'p1', agent_id: 'local',
      draft_id: draft.draft_id, base_revision: draft.revision, contract_sha256: draft.contract_sha256,
      commands: [{ type: 'set_config', path: ['threads'], value: 12 }],
    }) } });
    await user.click(button('Preview changes'));
    await user.click(button('Apply all to draft'));
    return user;
  }

  async function viewSettingsAfterLostReply() {
    api.getWorkflowSchema.mockResolvedValue({
      ...schema,
      config_schema: {
        ...schema.config_schema, properties: { ...schema.config_schema.properties, batch: { type: 'integer', default: 4 } },
      },
      option_schema: {
        ...schema.option_schema, properties: { ...schema.option_schema.properties, verbose: { type: 'boolean', default: false } },
        if: { required: ['verbose'], properties: { verbose: { const: false } } },
        then: { properties: { debug: { type: 'boolean', default: false } } },
      },
    });
    api.putIntakeDraft.mockRejectedValueOnce(new TypeError('Lost proposal reply'));
    const user = await applyProposal();
    await user.click(button('Workflow settings'));
    expect(await screen.findByLabelText('batch')).toHaveValue(4);
    expect(screen.getByLabelText('verbose')).not.toBeChecked();
    return user;
  }

  it.each([
    [draft.options, draft.options],
    [{}, { audited: false, verbose: false }],
  ])('keeps the original request paused when displaying defaults for options %j', async (options, initial) => {
    api.getIntakeDraft.mockResolvedValue({ ...draft, options });
    const user = await viewSettingsAfterLostReply();
    expect(api.validateWorkflow.mock.calls[0][1].options).toEqual(initial);
    expect(screen.getByLabelText('debug')).not.toBeChecked();
    expect(screen.getByRole('link', { name: 'Check Runs first' })).toBeVisible();
    expect(screen.queryByText('Retry save')).toBeNull();
    expect(api.getIntakeDraft).toHaveBeenCalledTimes(1);
    await user.click(button('Review'));
    expect(button('Prepare run')).toBeDisabled();
    await user.click(button('Check draft revision'));
    expect(await screen.findByRole('button', { name: 'Retry preparation' })).toBeEnabled();
    expect(api.getIntakeDraft).toHaveBeenCalledTimes(2);
    expect(api.createRun).toHaveBeenCalledTimes(1);
    api.createRun.mockResolvedValueOnce({ run: { ...created.run, state: 'planned' } });
    await user.click(button('Retry preparation'));
    await screen.findByText('Run opened');
    expect(api.createRun).toHaveBeenCalledTimes(2);
    expect(api.createRun.mock.calls[1]).toEqual(api.createRun.mock.calls[0]);
    expect(api.validateWorkflow).toHaveBeenCalledTimes(1);
    expect(api.putIntakeDraft).toHaveBeenCalledTimes(1);
  });

  it('saves an explicitly entered default only on request and leaves untouched options sparse', async () => {
    const user = await viewSettingsAfterLostReply();
    fireEvent.input(screen.getByLabelText('batch'), { target: { value: '04' } });
    expect(screen.queryByText('Check draft revision')).toBeNull();
    expect(api.putIntakeDraft).toHaveBeenCalledTimes(1);
    api.putIntakeDraft.mockImplementationOnce(async (_, body) => ({ ...draft, ...body, revision: 3 }));
    await user.click(button('Retry save'));
    await screen.findByText('Draft saved · revision 3');
    const body = api.putIntakeDraft.mock.calls[1][1];
    expect(body.config).toEqual({ ...draft.config, batch: 4 });
    expect(body.options).toEqual(draft.options);
    await user.click(button('Review'));
    expect(button('Prepare run')).toBeEnabled();
    expect(screen.queryByText('Retry preparation')).toBeNull();
    expect(api.createRun).toHaveBeenCalledTimes(1);
  });

  it.each([draft.config, {}])('keeps the rejection after closing review and viewing defaults for config %j', async config => {
    api.getIntakeDraft.mockResolvedValue({ ...draft, config });
    api.getWorkflowSchema.mockResolvedValue({
      ...schema, config_schema: {
        ...schema.config_schema, properties: { ...schema.config_schema.properties, batch: { type: 'integer', default: 4 } },
        if: { required: ['batch'] }, then: { properties: { debug: { type: 'boolean', default: false } } },
      },
    });
    let reject!: (error: Error) => void;
    api.putIntakeDraft.mockImplementationOnce(() => new Promise((_, fail) => { reject = fail; }));
    const user = await applyProposal();
    expect(api.validateWorkflow.mock.calls[0][1].config).toEqual(config);
    await user.click(button('Close dialog'));
    expect(button('Retry preparation')).toBeDisabled();
    await act(async () => reject(new ApiError(422, 'INVALID_REQUEST', 'Rejected')));
    expect(screen.getByText(/proposal was rejected/i)).toBeVisible();
    expect(screen.getByText('Draft saved · revision 2')).toBeVisible();
    expect(button('Retry preparation')).toBeEnabled();
    await user.click(button('Workflow settings'));
    expect(await screen.findByLabelText('batch')).toHaveValue(4);
    expect(screen.getByLabelText('debug')).not.toBeChecked();
    expect(screen.getByText(/proposal was rejected/i)).toBeVisible();
    expect(api.getIntakeDraft).toHaveBeenCalledTimes(1);
    await user.click(button('Review'));
    expect(button('Retry preparation')).toBeEnabled();
    expect(screen.queryByText('Retry save')).toBeNull();
    expect(api.putIntakeDraft).toHaveBeenCalledTimes(1);
    expect(api.createRun).toHaveBeenCalledTimes(1);
  });

  it('checks a truncated proposal reply without rewriting the draft and expires the retry on a newer revision', async () => {
    api.putIntakeDraft.mockRejectedValueOnce(new SyntaxError('Partial JSON'));
    const user = await applyProposal();
    expect(await screen.findByText(/confirm whether the proposal was applied/i)).toHaveTextContent('Check Runs first');
    expect(screen.queryByRole('dialog')).toBeNull();
    expect(screen.queryByText('Retry save')).toBeNull();
    expect(screen.queryByText('Retry preparation')).toBeNull();
    expect(button('Prepare run')).toBeDisabled();
    expect(button('Prepare run')).toHaveAccessibleDescription(/until the draft revision is verified/);
    api.getIntakeDraft.mockResolvedValue({ ...draft, revision: 3, config: { threads: 12 } });
    await user.click(button('Check draft revision'));
    expect(await screen.findByText('Draft conflict · revision 2')).toBeVisible();
    expect(button('Prepare run')).toBeDisabled();
    await user.click(button('Load server draft'));
    await screen.findByText('Draft saved · revision 3');
    expect(screen.queryByText('Retry preparation')).toBeNull();
    expect(button('Prepare run')).toBeEnabled();
    expect(api.putIntakeDraft).toHaveBeenCalledTimes(1);
    expect(api.validateWorkflow).toHaveBeenCalledTimes(1);
    expect(api.createRun).toHaveBeenCalledTimes(1);
  });
});

describe('saved conditional settings', () => {
  const groupSchema = { type: 'object', properties: { enabled: { type: 'boolean' }, limit: { type: 'integer', default: 3 } } };
  const successive = {
    type: 'object', properties: { batch: { type: 'integer', default: 4 }, debug: { type: 'integer' } },
    if: { required: ['batch'] }, then: { properties: { debug: { default: 11 } } },
  };

  async function openSettings(config: object, fields: object = { group: groupSchema }, conditions: object = {}) {
    const user = userEvent.setup();
    const properties = { count: { type: 'integer' }, ...fields };
    api.getWorkflowSchema.mockResolvedValue({ ...schema, config_schema: { ...schema.config_schema, properties, ...conditions } });
    api.getIntakeDraft.mockResolvedValue({ ...draft, revision: 1, config: { ...config, count: 5 } });
    api.putIntakeDraft.mockImplementation(async (_, body) => JSON.parse(JSON.stringify({ ...draft, ...body, revision: body.base_revision + 1 })));
    mount();
    await user.click(await screen.findByRole('button', { name: 'Workflow settings' }));
    expect(await screen.findByLabelText('count')).toHaveValue(5);
    expect(screen.getByText('Draft saved · revision 1')).toBeVisible();
    expect(api.putIntakeDraft).not.toHaveBeenCalled();
    return user;
  }

  async function expectSave(revision: number, config: object) {
    await screen.findByText(`Draft saved · revision ${revision}`, {}, { timeout: 2000 });
    expect(api.putIntakeDraft).toHaveBeenCalledTimes(revision - 1);
    const body = api.putIntakeDraft.mock.lastCall![1];
    expect(body.base_revision).toBe(revision - 1);
    expect(body.config).toStrictEqual(config);
    expect(parse(body.yaml_text)).toStrictEqual(config);
  }

  it('saves the input field alone and keeps a deliberate re-entry of the displayed default', async () => {
    await openSettings({}, { limit: { type: 'integer', default: 5 } });
    expect(screen.getByLabelText('limit')).toHaveValue(5);
    fireEvent.input(screen.getByLabelText('count'), { target: { value: '0' } });
    await expectSave(2, { count: 0 });
    fireEvent.input(screen.getByLabelText('limit'), { target: { value: '05' } });
    await expectSave(3, { count: 0, limit: 5 });
  });

  it.each([{ enabled: false }, { enabled: false, limit: 3 }])(
    'retains the saved fields in %j when editing only count', async group => {
      await openSettings({ group });
      expect(screen.getByLabelText('limit')).toHaveValue(group.limit ?? null);
      fireEvent.input(screen.getByLabelText('count'), { target: { value: '0' } });
      await expectSave(2, { group, count: 0 });
      expect(screen.getByLabelText('limit')).toHaveValue(group.limit ?? null);
    },
  );

  it.each([
    { location: 'separate', config: { group: { enabled: false } }, fields: { group: groupSchema, extra: successive } },
    { location: 'nested', config: { extra: { group: { enabled: false } } }, fields: {
      extra: { ...successive, properties: { ...successive.properties, group: groupSchema } },
    } },
  ])('resolves successive defaults beside a $location closed group without filling it', async ({ config, fields }) => {
    await openSettings(config, fields);
    expect(screen.getByLabelText('batch')).toHaveValue(4);
    expect(screen.getByLabelText('debug')).toHaveValue(11);
    expect(screen.getByLabelText('limit')).toHaveValue(null);
  });

  it('only lists saved fields when closing an open sibling with successive defaults', async () => {
    const extra = {
      ...successive,
      properties: { ...successive.properties, enabled: { type: 'boolean', title: 'Extra' }, note: { type: 'string' } },
    };
    const user = await openSettings({ group: { enabled: false }, extra: { enabled: true, note: 'keep' } },
      { group: groupSchema, extra });
    expect(screen.getByLabelText('debug')).toHaveValue(11);
    await user.click(screen.getByLabelText('Extra'));
    const dialog = within(screen.getByRole('dialog'));
    expect(dialog.getAllByRole('listitem').map(item => item.textContent)).toEqual(['extra.note']);
    expect(api.putIntakeDraft).not.toHaveBeenCalled();
  });

  it.each([
    { source: 'base', saved: {}, expected: 'b' },
    { source: 'else', saved: {}, expected: 'b' },
    { source: 'else', saved: { x: 'bb' }, expected: 'bb' },
  ])('shows the final enum choice and preserves only the saved value with $source defaults and $saved', async ({ source, saved, expected }) => {
    const group = { enabled: false };
    const x = source === 'base' ? { type: 'string', default: 'a' } : { type: 'string' };
    await openSettings({ group, ...saved }, { group: groupSchema, batch: { type: 'integer', default: 4 }, x }, {
      if: { required: ['batch'] },
      then: { properties: { x: { type: 'string', enum: ['b', 'bb'], default: 'b' } } },
      ...(source === 'else' && { else: { properties: { x: { type: 'string', enum: ['a', 'aa'], default: 'a' } } } }),
    });
    expect(screen.getByLabelText('batch')).toHaveValue(4);
    expect(screen.getByLabelText('x')).toHaveValue(expected);
    fireEvent.input(screen.getByLabelText('count'), { target: { value: '0' } });
    await expectSave(2, { group, count: 0, ...saved });
    expect(screen.getByLabelText('x')).toHaveValue(expected);
  });

  const conditionalExtra = {
    type: 'object',
    properties: { enabled: { type: 'boolean' }, batch: { type: 'integer', default: 4 }, x: { type: 'string' } },
    if: { required: ['batch'] },
    then: { properties: { x: { type: 'string', enum: ['b', 'bb'], default: 'b' } } },
    else: { properties: { x: { type: 'string', default: 'a' } } },
  };

  it.each([
    { choice: { default: 'b' }, saved: {}, expected: { x: 'b' } },
    { choice: {}, saved: {}, expected: {} },
    { choice: {}, saved: { x: 'bb' }, expected: { x: 'bb' } },
  ])('keeps an implicit allOf choice display-only with $choice and $saved', async ({ choice, saved, expected }) => {
    const group = { enabled: false, limit: 3 };
    const extra = {
      ...conditionalExtra,
      allOf: [{ properties: { batch: { minimum: 1 } } }],
      then: { properties: { x: { type: 'string', enum: ['b', 'bb'], ...choice } } },
    };
    await openSettings({ group, extra: { enabled: true, ...saved } }, { group: groupSchema, extra });
    expect(screen.getByLabelText('x')).toHaveValue(expected.x ?? '');
    fireEvent.input(screen.getByLabelText('count'), { target: { value: '0' } });
    await expectSave(2, { group, count: 0, extra: { enabled: true, ...saved } });
    expect(screen.getByLabelText('x')).toHaveValue(expected.x ?? '');
  });

  function sharedChoices(choice: object) {
    return {
      ...conditionalExtra,
      if: { required: ['batch'], properties: { batch: { const: 4 } } },
      then: { properties: { x: { type: 'string', enum: ['b', 'bb', 'a'], ...choice } } },
      else: { properties: { x: { type: 'string', enum: ['a', 'aa'], default: 'a' } } },
      allOf: [{
        if: { required: ['batch', 'x'], properties: { batch: { const: 4 }, x: { const: 'a' } } },
        then: { required: ['note'] },
      }],
    };
  }

  it.each([
    { batch: undefined, choice: {}, expected: {} },
    { batch: undefined, choice: { default: 'b' }, expected: { x: 'b' } },
    { batch: 6, choice: {}, expected: {} },
    { batch: 6, choice: { default: 'b' }, expected: { x: 'b' } },
  ])('does not save a display-only shared choice with batch $batch and $choice', async ({ batch, choice, expected }) => {
    const group = { enabled: false, limit: 3 };
    const stored = { enabled: true, zero: 0, flag: false };
    const extra = sharedChoices(choice);
    const switching = batch !== undefined;
    const original = { group, extra: switching ? { ...stored, batch } : stored };
    const user = await openSettings(original, { group: groupSchema, extra });
    const selected = switching ? 'a' : expected.x ?? '';
    expect(screen.getByLabelText('x')).toHaveValue(selected);
    await user.click(screen.getByRole('button', { name: 'Split' }));
    expect(screen.getByLabelText('x')).toHaveValue(selected);
    expect(api.putIntakeDraft).not.toHaveBeenCalled();
    if (switching) fireEvent.input(screen.getByLabelText('batch'), { target: { value: '4' } });
    else fireEvent.input(screen.getByLabelText('count'), { target: { value: '0' } });
    expect(screen.getByLabelText('x')).toHaveValue(expected.x ?? '');
    await expectSave(2, { group, count: switching ? 5 : 0, extra: switching ? { ...stored, batch: 4, ...expected } : stored });
    expect(screen.getByLabelText('x')).toHaveValue(expected.x ?? '');
  });

  it('keeps a filtered split view sparse through blur until the first real switch', async () => {
    const group = { enabled: false, limit: 3 };
    const user = await openSettings({ group, extra: { batch: 6 } },
      { group: groupSchema, extra: sharedChoices({}) }, { additionalProperties: false });
    await user.click(button('Split'));
    const search = screen.getByPlaceholderText('Filter parameter key or title…');
    await user.type(search, 'extra');
    await user.click(screen.getByLabelText('batch'));
    await user.tab();
    expect(screen.getByLabelText('x')).toHaveValue('a');
    expect(screen.queryByText(/additional properties/i)).toBeNull();
    await user.clear(search);
    expect(screen.getByText('Draft saved · revision 1')).toBeVisible();
    expect(api.putIntakeDraft).not.toHaveBeenCalled();
    fireEvent.input(screen.getByLabelText('batch'), { target: { value: '4' } });
    await expectSave(2, { group, count: 5, extra: { batch: 4 } });
    expect(screen.getByLabelText('x')).toHaveValue('');
  });

  it.each([{ choice: {}, expected: {} }, { choice: { default: 'b' }, expected: { x: 'b' } }])(
    'resolves array choices per row and edits only the targeted input with $choice', async ({ choice, expected }) => {
      const first = { batch: 6, x: 'aa' };
      const stored = { batch: 6, x: 'a', note: 'keep' };
      const original = [first, { batch: 6 }, { zero: 0, flag: false }, stored];
      const user = await openSettings({ extra: original }, { extra: { type: 'array', items: sharedChoices(choice) } });
      const selections = () => screen.getAllByLabelText('x').map(field => (field as HTMLSelectElement).value);
      expect(selections()).toEqual(['aa', 'a', expected.x ?? '', 'a']);
      await user.click(button('Split'));
      expect(selections()).toEqual(['aa', 'a', expected.x ?? '', 'a']);
      expect(api.putIntakeDraft).not.toHaveBeenCalled();
      fireEvent.input(screen.getAllByLabelText('batch')[1], { target: { value: '4' } });
      const resolved = { batch: 4, ...expected };
      const config = { count: 5, extra: [first, resolved, original[2], stored] };
      expect(selections()).toEqual(['aa', expected.x ?? '', expected.x ?? '', 'a']);
      await expectSave(2, config);
      fireEvent.input(screen.getAllByLabelText('batch')[3], { target: { value: '4' } });
      await expectSave(3, { ...config, extra: [...config.extra.slice(0, 3), { ...stored, batch: 4 }] });
      expect(selections()).toEqual(['aa', expected.x ?? '', expected.x ?? '', 'a']);
    },
  );

  it('resolves matching rows the same way regardless of which one is edited first', async () => {
    const extra = [{ batch: 6 }, { batch: 6 }];
    await openSettings({ extra }, { extra: { type: 'array', items: sharedChoices({ default: 'b' }) } });
    const changed = { batch: 4, x: 'b' };
    fireEvent.input(screen.getAllByLabelText('batch')[1], { target: { value: '4' } });
    await expectSave(2, { count: 5, extra: [extra[0], changed] });
    fireEvent.input(screen.getAllByLabelText('batch')[0], { target: { value: '4' } });
    await expectSave(3, { count: 5, extra: [changed, changed] });
    for (const field of screen.getAllByLabelText('x')) expect(field).toHaveValue('b');
  });

  it('omits an invalidated optional choice until the user picks a new one', async () => {
    const group = { enabled: false };
    const extra = {
      ...conditionalExtra,
      if: { required: ['batch'], properties: { batch: { const: 4 } } },
      else: { properties: { x: { type: 'string', enum: ['a', 'aa'] } } },
    };
    const stored = { enabled: true, note: 'keep', zero: 0, flag: false };
    const user = await openSettings({ group, extra: { ...stored, x: 'bb' } }, { group: groupSchema, extra });
    expect(screen.getByLabelText('x')).toHaveValue('bb');
    fireEvent.input(screen.getByLabelText('batch'), { target: { value: '6' } });
    const changed = { ...stored, batch: 6 };
    await expectSave(2, { group, count: 5, extra: changed });
    expect(screen.getByLabelText('x')).toHaveValue('');
    await user.selectOptions(screen.getByLabelText('x'), 'aa');
    await expectSave(3, { group, count: 5, extra: { ...changed, x: 'aa' } });
    await user.selectOptions(screen.getByLabelText('x'), '');
    await expectSave(4, { group, count: 5, extra: changed });
  });

  it.each([{ saved: {}, expected: 'b' }, { saved: { x: 'bb' }, expected: 'bb' }])(
    'keeps the active sibling choice sparse when only count changes with $saved', async ({ saved, expected }) => {
      const group = { enabled: false };
      await openSettings({ group, extra: { enabled: true, ...saved } }, { group: groupSchema, extra: conditionalExtra });
      expect(screen.getByLabelText('batch')).toHaveValue(4);
      expect(screen.getByLabelText('x')).toHaveValue(expected);
      fireEvent.input(screen.getByLabelText('count'), { target: { value: '0' } });
      await expectSave(2, { group, count: 0, extra: { enabled: true, ...saved } });
      expect(screen.getByLabelText('x')).toHaveValue(expected);
    },
  );

  it('reconciles nested choices before saving either direction of a branch switch', async () => {
    const group = { enabled: false };
    const extra = {
      ...conditionalExtra,
      if: { required: ['batch'], properties: { batch: { const: 4 } } },
      else: { properties: { x: { type: 'string', enum: ['a', 'aa'], default: 'a' } } },
    };
    await openSettings({ group, extra: { enabled: true, batch: 4, x: 'bb' } }, { group: groupSchema, extra });
    expect(screen.getByLabelText('x')).toHaveValue('bb');
    fireEvent.input(screen.getByLabelText('batch'), { target: { value: '6' } });
    expect(screen.getByLabelText('x')).toHaveValue('a');
    await expectSave(2, { group, count: 5, extra: { enabled: true, batch: 6, x: 'a' } });
    fireEvent.input(screen.getByLabelText('batch'), { target: { value: '4' } });
    expect(screen.getByLabelText('x')).toHaveValue('b');
    await expectSave(3, { group, count: 5, extra: { enabled: true, batch: 4, x: 'b' } });
  });

  it('blocks an unstable form even when the root switch is on and a child is closed', async () => {
    api.getWorkflowSchema.mockResolvedValue({ ...schema, config_schema: {
      ...schema.config_schema, properties: { enabled: { type: 'boolean' }, group: groupSchema, x: { type: 'string' } },
      if: { required: ['x'], properties: { x: { const: 'a' } } },
      then: { properties: { x: { type: 'string', enum: ['b', 'bb'], default: 'b' } } },
      else: { properties: { x: { type: 'string', enum: ['a', 'aa'], default: 'a' } } },
    } });
    api.getIntakeDraft.mockResolvedValue({ ...draft, config: { enabled: true, group: { enabled: false } } });
    mount();
    await userEvent.click(await screen.findByRole('button', { name: 'Workflow settings' }));
    expect(await screen.findByText('Could not resolve workflow defaults. Your draft is unchanged.')).toBeVisible();
    expect(screen.queryByRole('group', { name: 'Config view mode' })).toBeNull();
    expect(api.putIntakeDraft).not.toHaveBeenCalled();
    expect(api.createRun).not.toHaveBeenCalled();
  });

  it.each(['Split', 'YAML'])('keeps cyclic YAML editable in %s and saves only the correction', async mode => {
    const group = { enabled: false };
    const user = await openSettings({ group, batch: 4 }, {
      group: groupSchema, batch: { type: 'integer', default: 4 }, x: { type: 'string' },
    }, {
      if: { properties: { batch: { const: 6 }, x: { const: 'a' } } },
      then: conditionalExtra.then,
      else: { properties: { x: { type: 'string', enum: ['a', 'aa'], default: 'a' } } },
    });
    await user.click(button(mode));
    const editor = await screen.findByLabelText('Config YAML editor');
    const text = 'group: {enabled: false}\ncount: 5\nbatch: 6 # keep this text\n';
    fireEvent.change(editor, { target: { value: text } });
    const notice = screen.getByText('Could not resolve workflow defaults. Your draft is unchanged.');
    expect(notice).toBeVisible();
    expect(editor).toHaveValue(text);
    expect(button('Form')).toBeDisabled();
    expect(api.putIntakeDraft).not.toHaveBeenCalled();
    fireEvent.change(editor, { target: { value: text.replace('6', '5') } });
    expect(notice).not.toBeInTheDocument();
    expect(button('Form')).toBeEnabled();
    await screen.findByText('Draft saved · revision 2', {}, { timeout: 2000 });
    expect(api.putIntakeDraft).toHaveBeenCalledTimes(1);
    // Parsed YAML maps have null prototypes. Compare the serialized request.
    const body = JSON.parse(JSON.stringify(api.putIntakeDraft.mock.calls[0][1]));
    expect(body.base_revision).toBe(1);
    expect(body.config).toStrictEqual({ group, count: 5, batch: 5 });
    expect(parse(body.yaml_text)).toStrictEqual(body.config);
  });

  it('retains YAML formatting and undo after a JSON save receipt', async () => {
    const group = { enabled: true, limit: 7 };
    const user = await openSettings({ group });
    await user.click(screen.getByLabelText('enabled'));
    await user.click(button('Clear 1 field(s)'));
    await expectSave(2, { group: { enabled: false }, count: 5 });
    await user.click(button('YAML'));
    const yaml = await screen.findByLabelText('Config YAML editor');
    const text = 'group: {enabled: false}\ncount: 0 # note';
    fireEvent.change(yaml, { target: { value: text } });
    await expectSave(3, { group: { enabled: false }, count: 0 });
    expect(yaml).toHaveValue(text);
    await user.click(button('Undo conditional clear'));
    await expectSave(4, { group, count: 0 });
  });

  it('keeps undo through the clear receipt and a subsequent save outside the group', async () => {
    const group = { enabled: true, limit: 7 };
    const user = await openSettings({ group });
    await user.click(screen.getByLabelText('enabled'));
    await user.click(button('Clear 1 field(s)'));
    await expectSave(2, { group: { enabled: false }, count: 5 });
    expect(screen.getByLabelText('limit')).toHaveValue(null);
    fireEvent.input(screen.getByLabelText('count'), { target: { value: '0' } });
    await expectSave(3, { group: { enabled: false }, count: 0 });
    await user.click(button('Undo conditional clear'));
    await expectSave(4, { group, count: 0 });
    expect(screen.getByLabelText('limit')).toHaveValue(7);
    expect(screen.getByLabelText('count')).toHaveValue(0);
  });
});

describe('workflow-driven draft', () => {
  it('keeps an ordinary 422 save failure retryable', async () => {
    const user = userEvent.setup();
    api.putIntakeDraft.mockRejectedValueOnce(new ApiError(422, 'INVALID_REQUEST', 'Rejected'))
      .mockImplementationOnce(async (_, body) => ({ ...draft, ...body, revision: 3 }));
    mount();
    fireEvent.change(await screen.findByLabelText('Sample 1 score'), { target: { value: '37' } });
    await screen.findByText('Draft error · revision 2', {}, { timeout: 2000 });
    expect(screen.getByText(/Draft not saved/)).toBeVisible();
    expect(screen.getByText('Rejected')).toBeVisible();
    await user.click(button('Retry save'));
    await screen.findByText('Draft saved · revision 3');
    expect(api.putIntakeDraft).toHaveBeenCalledTimes(2);
    expect(api.putIntakeDraft.mock.calls[1]).toEqual(api.putIntakeDraft.mock.calls[0]);
    expect(screen.getByLabelText('Sample 1 score')).toHaveValue('37');
  });

  it('retries a failed revision check without saving or replacing local edits until explicit reload', async () => {
    const user = userEvent.setup();
    mount();
    await user.click(await screen.findByRole('button', { name: 'Workflow settings' }));
    const threads = await screen.findByRole('spinbutton');
    fireEvent.input(threads, { target: { value: '17' } });
    api.getIntakeDraft.mockRejectedValueOnce(new Error('Unavailable'))
      .mockResolvedValue({ ...draft, revision: 3, config: { threads: 53 } });
    fireEvent(window, new Event('offline'));
    fireEvent(window, new Event('online'));
    const retry = await screen.findByRole('button', { name: 'Retry check' });
    expect(threads).toHaveValue(17);
    expect(button('Export local copy')).toBeEnabled();
    expect(button('Import proposal')).toBeDisabled();
    expect(screen.queryByText('Load server draft')).toBeNull();
    expect(api.getIntakeDraft).toHaveBeenCalledTimes(2);
    await user.click(retry);
    await screen.findByText('Draft conflict · revision 2');
    expect(threads).toHaveValue(17);
    expect(threads).toBeDisabled();
    expect(button('Export local copy')).toBeEnabled();
    await user.click(button('Load server draft'));
    await screen.findByText('Draft saved · revision 3');
    expect(threads).toHaveValue(53);
    expect(api.putIntakeDraft).not.toHaveBeenCalled();
  });

  it('displays ordinary defaults without marking a saved empty draft as changed', async () => {
    const user = userEvent.setup();
    api.getIntakeDraft.mockResolvedValue({ ...draft, config: {}, options: {} });
    mount();
    await user.click(await screen.findByRole('button', { name: 'Workflow settings' }));
    expect(await screen.findByRole('spinbutton')).toHaveValue(8);
    expect(screen.queryByLabelText('Changed settings')).toBeNull();
    expect(screen.queryByRole('group', { name: 'Parameter file' })).toBeNull();
    await user.click(button('YAML'));
    expect((await screen.findByLabelText('Config YAML editor') as HTMLTextAreaElement).value.trim()).toBe('{}');
    expect(api.putIntakeDraft).not.toHaveBeenCalled();
  });

  it('keeps a read-only upstream catalog accessible without editable settings', async () => {
    const user = userEvent.setup();
    api.getWorkflowSchema.mockResolvedValue({
      ...schema, config_schema: {
        ...schema.config_schema, properties: {},
        'x-helixweave-parameters': [{ group: 'Files', name: 'input', status: 'managed' }],
      },
      option_schema: { ...schema.option_schema, properties: {} },
    });
    api.getIntakeDraft.mockResolvedValue({ ...draft, config: {}, options: {} });
    mount();
    await user.click(await screen.findByRole('button', { name: 'Workflow settings' }));
    expect(await screen.findByText('--input')).toBeVisible();
    expect(screen.queryByRole('group', { name: 'Config view mode' })).toBeNull();
    expect(screen.queryByRole('group', { name: 'Parameter file' })).toBeNull();
    expect(api.putIntakeDraft).not.toHaveBeenCalled();
  });

  it('counts exact IDs separately from records and previews a schema column absent from the first row', async () => {
    const user = userEvent.setup();
    mount();
    expect(await screen.findByRole('heading', { name: '2 distinct samples · 3 records' })).toBeVisible();
    expect(screen.getByText('One row per lane.')).toBeVisible();
    expect(button('Workflow settings')).toHaveAttribute('aria-expanded', 'false');
    expect(screen.queryByRole('spinbutton')).toBeNull();
    expect(screen.queryByRole('button', { name: /Scan files/ })).toBeNull();
    await user.click(button('threads = 16'));
    expect(await screen.findByRole('spinbutton')).toHaveFocus();
    await user.click(button('Review'));
    const preview = within(screen.getByRole('region', { name: 'Submission preview' }));
    expect(preview.getByRole('columnheader', { name: 'score' })).toBeVisible();
    expect(preview.getAllByText('—')).toHaveLength(2);
    expect(preview.getByText('0')).toBeVisible();
    expect(button('Prepare run')).toBeEnabled();
    await user.click(button('Locate in d1'));
    await waitFor(() => expect(document.activeElement).toHaveAttribute('data-cell', 'r2:score'));
  });

  it('reveals a conditional error through a filter and a pending confirmation before submission', async () => {
    const user = userEvent.setup();
    api.getIntakeDraft.mockResolvedValue({
      ...draft,
      sample_rows: [rows[0], { ...rows[1], cells: { ...rows[1].cells, score: '' } }, rows[2]],
      intake: { issues: [{ path: 'rows[2].lane_id', severity: 'needs_review', code: 'VERIFY' }] },
    });
    mount();
    expect(await screen.findByText('Confirmation required · VERIFY')).toBeVisible();
    expect(screen.getByText(/Record 2 · score must have required property/)).toBeVisible();
    await user.type(screen.getByRole('searchbox'), 'L3');
    await user.click(button('Review'));
    expect(button('Prepare run')).toBeDisabled();
    await user.click(button('Focus samples[1].score'));
    await waitFor(() => expect(document.activeElement).toHaveAttribute('data-cell', 'r2:score'));
    expect(document.activeElement).toHaveAttribute('aria-invalid', 'true');
    expect(screen.getByRole('searchbox')).toHaveValue('');
    expect(api.putIntakeDraft).not.toHaveBeenCalled();
  });

  it('points to missing R2 only on records whose workflow condition requires it', async () => {
    const user = userEvent.setup();
    const properties = {
      sample: { type: 'string' }, layout: { type: 'string', enum: ['SE', 'PE'] },
      fastq_1: { type: 'string' }, fastq_2: { type: 'string', title: 'R2' },
    };
    api.getWorkflowSchema.mockResolvedValue({
      ...schema, sample_schema: { ...schema.sample_schema, items: {
        type: 'object', additionalProperties: false, properties, required: ['sample', 'layout', 'fastq_1'],
        if: { properties: { layout: { const: 'PE' } } },
        then: { required: ['fastq_2'], properties: { fastq_2: { minLength: 1 } } },
      } },
    });
    api.getIntakeDraft.mockResolvedValue({ ...draft, sample_rows: [
      { row_id: 'single', cells: { sample: 'S1', layout: 'SE', fastq_1: 'a', fastq_2: '' } },
      { row_id: 'paired', cells: { sample: 'S2', layout: 'PE', fastq_1: 'b' } },
    ] });
    mount();
    expect(await screen.findByLabelText('Sample S1 R2')).not.toHaveAttribute('aria-invalid');
    expect(screen.getByLabelText('Sample S2 R2')).toHaveAttribute('aria-invalid', 'true');
    await user.click(button('Review'));
    expect(button('Prepare run')).toBeDisabled();
    await user.click(button('Focus samples[1].fastq_2'));
    await waitFor(() => expect(screen.getByLabelText('Sample S2 R2')).toHaveFocus());
  });

  it('shows the revision check when leaving with offline edits and waits for a successful save', async () => {
    const user = userEvent.setup();
    const router = mount();
    const score = await screen.findByLabelText('Sample 1 score');
    api.getIntakeDraft.mockRejectedValueOnce(new Error('Unavailable'));
    fireEvent(window, new Event('offline'));
    const retry = await screen.findByRole('button', { name: 'Retry check' });
    fireEvent.change(score, { target: { value: '47' } });
    await act(() => router.navigate('/runs/other'));
    const dialog = screen.getByRole('dialog', { name: 'Saving paused' });
    expect(dialog).toHaveTextContent(/Stay.*Retry check/);
    expect(within(dialog).getByRole('button', { name: 'Export local copy' })).toBeEnabled();
    await user.click(button('Stay'));
    expect(score).toHaveValue('47');

    let verify!: (value: typeof draft) => void;
    api.getIntakeDraft.mockImplementationOnce(() => new Promise(resolve => { verify = resolve; }));
    api.putIntakeDraft.mockImplementationOnce(async (_, body) => ({ ...draft, ...body, revision: 3 }));
    await user.click(retry);
    await act(() => router.navigate('/runs/other'));
    expect(screen.getByRole('dialog')).toHaveTextContent('Checking draft revision');
    expect(api.putIntakeDraft).not.toHaveBeenCalled();
    await act(async () => verify(draft));
    expect(screen.getByRole('dialog')).toHaveTextContent('Saving your draft');
    await screen.findByText('Run opened', {}, { timeout: 2000 });
    expect(api.putIntakeDraft).toHaveBeenCalledTimes(1);
    expect(api.putIntakeDraft.mock.calls[0][1].sample_rows[2].cells.score).toBe('47');
  });

  it('keeps an interrupted save unconfirmed when leaving and allows explicit departure', async () => {
    const user = userEvent.setup();
    let rejectSave!: (error: Error) => void;
    api.putIntakeDraft.mockImplementationOnce(() => new Promise((_, reject) => { rejectSave = reject; }));
    const router = mount();
    const score = await screen.findByLabelText('Sample 1 score');
    fireEvent.change(score, { target: { value: '42' } });
    await screen.findByText('Draft saving · revision 2', {}, { timeout: 2000 });
    await act(() => router.navigate('/workflows/two/new-run'));
    expect(screen.getByRole('dialog')).toHaveTextContent('Saving your draft');
    expect(router.state.location.pathname).toBe('/workflows/one/new-run');
    await act(async () => rejectSave(new Error('offline')));
    expect(screen.getByRole('dialog')).toHaveTextContent(/could not confirm/i);
    expect(screen.getByRole('dialog')).not.toHaveTextContent(/without saving|unsaved changes/i);
    await user.click(button('Stay'));
    expect(score).toHaveValue('42');
    api.getIntakeDraft.mockResolvedValueOnce({ ...draft, workflow_id: 'two', pack_id: 'two', draft_id: 'd2' });
    await act(() => router.navigate('/workflows/two/new-run'));
    await user.click(button('Leave anyway'));
    expect(await screen.findByRole('button', { name: 'Locate in d2' })).toBeVisible();
    expect(api.putIntakeDraft).toHaveBeenCalledTimes(1);
  });

  it.each([
    { failure: new TypeError('Connection reset'), conflict: false },
    { failure: new SyntaxError('Incomplete response'), conflict: true },
  ])('keeps the latest input until explicit retry after $failure.message', async ({ failure, conflict }) => {
    let rejectSave!: (error: Error) => void;
    api.putIntakeDraft.mockImplementationOnce(() => new Promise((_, reject) => { rejectSave = reject; }));
    if (conflict) api.putIntakeDraft.mockRejectedValueOnce(new ApiError(409, 'REVISION_CONFLICT', 'Stale'));
    else api.putIntakeDraft.mockImplementationOnce(async (_, body) => ({ ...draft, ...body, revision: 3 }));
    mount();
    const score = await screen.findByLabelText('Sample 1 score');
    fireEvent.change(score, { target: { value: '23' } });
    await screen.findByText('Draft saving · revision 2', {}, { timeout: 2000 });
    fireEvent.change(score, { target: { value: '37' } });
    await act(async () => rejectSave(failure));
    expect(screen.getByText(/could not confirm whether/i)).toBeVisible();
    expect(screen.queryByText(/Draft not saved|Could not save this draft|Draft saved/i)).toBeNull();
    expect(button('Export local copy')).toBeEnabled();
    expect(button('Import proposal')).toBeDisabled();
    fireEvent.click(button('Review'));
    expect(button('Prepare run')).toBeDisabled();
    expect(api.createRun).not.toHaveBeenCalled();
    fireEvent.click(button('Edit inputs'));
    vi.useFakeTimers();
    try {
      fireEvent.change(score, { target: { value: '47' } });
      await act(async () => { await vi.advanceTimersByTimeAsync(2000); });
      expect(api.putIntakeDraft).toHaveBeenCalledTimes(1);
      expect(api.getIntakeDraft).toHaveBeenCalledTimes(1);
      await act(async () => { fireEvent.click(button('Retry save')); });
      await act(async () => { await vi.advanceTimersByTimeAsync(1000); });
    } finally {
      vi.useRealTimers();
    }
    expect(api.putIntakeDraft).toHaveBeenCalledTimes(2);
    const sent = api.putIntakeDraft.mock.calls[1][1];
    expect(sent).toMatchObject({ base_revision: 2, draft_id: draft.draft_id, contract_sha256: draft.contract_sha256 });
    expect(sent.sample_rows).toContainEqual({ ...rows[2], cells: { ...rows[2].cells, score: '47' } });
    expect(score).toHaveValue('47');
    expect(screen.getByText(conflict ? 'Draft conflict · revision 2' : 'Draft saved · revision 3')).toBeVisible();
    expect(screen.queryByText('Retry save')).toBeNull();
    if (conflict) expect(button('Load server draft')).toBeEnabled();
  });

  it('uses only record totals if any identity is undecided and shows no sample-only controls for another workflow', async () => {
    api.getIntakeDraft.mockResolvedValueOnce({ ...draft, sample_rows: [rows[0], { row_id: 'r2', cells: { lane_id: 'L2', mode: 'basic' } }] });
    const router = mount();
    expect(await screen.findByRole('heading', { name: '2 records' })).toBeVisible();
    api.getWorkflowSchema.mockResolvedValueOnce({
      ...schema, contract_sha256: 'b'.repeat(64), config_schema: { ...schema.config_schema, properties: {} },
      option_schema: { ...schema.option_schema, properties: {} },
      sample_schema: { ...schema.sample_schema, items: {
        type: 'object', additionalProperties: false, required: ['batch'], properties: { batch: { type: 'string', title: 'Batch' } },
      } },
    });
    api.getIntakeDraft.mockResolvedValueOnce({
      ...draft, workflow_id: 'two', pack_id: 'two', draft_id: 'd2', contract_sha256: 'b'.repeat(64), config: {}, options: {},
      sample_rows: [{ row_id: 'other', cells: { batch: '001' } }],
    });
    await act(() => router.navigate('/workflows/two/new-run'));
    expect(await screen.findByRole('heading', { name: '1 record' })).toBeVisible();
    expect(screen.getByLabelText('Record 1 Batch')).toHaveValue('001');
    expect(screen.queryByRole('button', { name: /Sort sample|Sample details|Workflow settings|Locate in d1/ })).toBeNull();
    expect(button('Locate in d2')).toBeVisible();
  });

  it('maps pasted cells by the displayed identity-first order without changing the workflow schema', async () => {
    const props = schema.sample_schema.items.properties;
    api.getWorkflowSchema.mockResolvedValue({
      ...schema, sample_schema: { ...schema.sample_schema, items: {
        ...schema.sample_schema.items, properties: { score: props.score, sample_id: props.sample_id, lane_id: props.lane_id, mode: props.mode },
      } },
    });
    mount();
    const first = await screen.findByLabelText('Sample 1 sample_id');
    const headers = screen.getAllByRole('columnheader');
    expect(headers[1]).toHaveTextContent('sample_id');
    expect(headers[2]).toHaveTextContent('score');
    await act(async () => {
      fireEvent.paste(first, { clipboardData: { getData: () => 'S002\t59' } });
    });
    expect(screen.getByLabelText('Sample S002 sample_id')).toHaveValue('S002');
    expect(screen.getByLabelText('Sample S002 score')).toHaveValue('59');
    expect(screen.getByLabelText('Sample S002 lane_id')).toHaveValue('L3');
  });

  it('keeps lane edits separate by record and excludes details from the validation request', async () => {
    const user = userEvent.setup();
    const source = rows.map(row => ({ ...row, annotations: { display_name: 'Original', batch_id: '001' } }));
    api.getIntakeDraft.mockResolvedValue({ ...draft, sample_rows: source });
    api.putIntakeDraft.mockImplementationOnce(async (_, body) => ({ ...draft, ...body, revision: 3 }));
    api.validateWorkflow.mockResolvedValueOnce({ valid: true, issues: [] });
    mount();
    await user.type(await screen.findByLabelText('Filter records'), 'L2');
    await user.click(screen.getByLabelText('Select record 2 for editing'));
    await user.click(button('Sample details'));
    const dialog = within(screen.getByRole('dialog'));
    expect(dialog.getByText('1 selected record')).toBeVisible();
    expect(dialog.queryByLabelText('Record 1 Display name')).toBeNull();
    await user.click(button('Paste TSV'));
    fireEvent.change(dialog.getByLabelText('Sample details TSV'), { target: { value: 'sample_id\tdisplay_name\n001\tBoth' } });
    expect(dialog.getByRole('alert')).toHaveTextContent('multiple records');
    expect(button('Apply details')).toBeDisabled();
    await user.click(button('Discard paste'));
    const name = dialog.getByLabelText('Record 2 Display name');
    await user.clear(name);
    await user.type(name, 'Bad/name');
    expect(button('Apply details')).toBeDisabled();
    await user.clear(name);
    await user.type(name, 'Lane B');
    await user.clear(dialog.getByLabelText('Record 2 Batch ID'));
    expect(dialog.getByRole('status')).toHaveTextContent('1 field cleared');
    expect(api.putIntakeDraft).not.toHaveBeenCalled();
    await user.click(button('Apply details'));
    await screen.findByText('Draft saved · revision 3', {}, { timeout: 2000 });
    expect(api.putIntakeDraft.mock.calls[0][1].sample_rows).toEqual([
      source[0], { ...rows[1], annotations: { display_name: 'Lane B' } }, source[2],
    ]);
    await user.click(button('Review'));
    await user.click(screen.getByText('Check without saving a copy'));
    await user.click(button('Check only'));
    await waitFor(() => expect(api.validateWorkflow).toHaveBeenCalledTimes(1));
    const request = api.validateWorkflow.mock.calls[0][1];
    expect(request.samples).toEqual([rows[0].cells, { ...rows[1].cells, score: 0 }, rows[2].cells]);
    expect(request).not.toHaveProperty('sample_annotations');
  });

  it('checks draft bytes with sample details before allowing an edit', async () => {
    const user = userEvent.setup();
    api.getWorkflowSchema.mockResolvedValue({ ...schema, limits: { ...schema.limits, max_request_bytes: 1000 } });
    mount();
    await user.click(await screen.findByRole('button', { name: 'Sample details' }));
    fireEvent.change(screen.getByLabelText('Record 1 Cell type'), { target: { value: '系'.repeat(250) } });
    expect(screen.getByRole('alert')).toHaveTextContent('draft size limit');
    expect(button('Apply details')).toBeDisabled();
    await user.click(button('Cancel'));
    expect(api.putIntakeDraft).not.toHaveBeenCalled();
  });

  it('appends valid rows to an incomplete draft while keeping submission blocked', async () => {
    const user = userEvent.setup();
    const partial = { ...rows[1], cells: { ...rows[1].cells, score: '' } };
    api.getWorkflowSchema.mockResolvedValue({ ...schema, sample_schema: { ...schema.sample_schema, minItems: 3 } });
    api.getIntakeDraft.mockResolvedValue({ ...draft, sample_rows: [partial] });
    api.putIntakeDraft.mockImplementationOnce(async (_, body) => ({ ...draft, ...body, revision: 3 }));
    mount();
    await user.click(await screen.findByRole('button', { name: 'Import TSV' }));
    pasteTable(tsv.replace('basic', 'extended'));
    expect(button('Append records')).toBeDisabled();
    expect(within(screen.getByRole('dialog')).getByRole('alert')).toHaveTextContent('score');
    pasteTable(tsv);
    await user.click(button('Append records'));
    await screen.findByText('Draft saved · revision 3', {}, { timeout: 2000 });
    expect(api.putIntakeDraft.mock.calls[0][1].sample_rows).toEqual([partial, expect.objectContaining({
      cells: { sample_id: 'S4', lane_id: 'L4', mode: 'basic', score: '' },
    })]);
    await user.click(button('Review'));
    expect(button('Prepare run')).toBeDisabled();
  });

  it('counts retained rows against the import byte limit only when appending', async () => {
    const user = userEvent.setup();
    api.getWorkflowSchema.mockResolvedValue({ ...schema, limits: { ...schema.limits, max_request_bytes: 1000 } });
    api.getIntakeDraft.mockResolvedValue({ ...draft, sample_rows: [{ ...rows[0], cells: { ...rows[0].cells, lane_id: 'L'.repeat(650) } }] });
    mount();
    await user.click(await screen.findByRole('button', { name: 'Import TSV' }));
    pasteTable(tsv.replace('L4', 'L'.repeat(300)));
    expect(button('Append records')).toBeDisabled();
    expect(within(screen.getByRole('dialog')).getByRole('alert')).toHaveTextContent('larger');
    await user.click(screen.getByRole('radio', { name: 'Replace all' }));
    expect(button('Replace records')).toBeEnabled();
  });

  it('previews content changes across reordered columns and records without pairing repeated samples', async () => {
    const user = userEvent.setup();
    mount();
    await user.click(await screen.findByRole('button', { name: 'Import TSV' }));
    await user.click(screen.getByRole('radio', { name: 'Replace all' }));
    const dialog = within(screen.getByRole('dialog'));
    const header = 'mode\tsample_id\tscore\tlane_id\n';
    pasteTable(header + 'basic\t1\t\tL3\nextended\t001\t0\tL2\nbasic\t001\t\tL1');
    expect(dialog.getByRole('status')).toHaveTextContent('0 added · 0 removed · 0 edited · 3 unchanged');
    expect(dialog.queryByRole('listitem')).toBeNull();

    pasteTable(header + 'basic\t1\t0\tL3\nextended\t001\t0\tL2\nbasic\tS4\t\tL4');
    const preview = dialog.getByRole('status');
    expect(preview).toHaveTextContent('1 added · 1 removed · 1 edited · 1 unchanged');
    expect(preview).toHaveTextContent('Edited · Record 3 → TSV line 2 · score');
    expect(preview).toHaveTextContent('Added · TSV line 4');
    expect(preview).toHaveTextContent('Removed · Record 1');
    expect(preview).toHaveTextContent('Workflow settings stay the same');

    pasteTable(header + 'basic\t1\t\tL3\nextended\t001\t0\tL2\nbasic\t001\t\tL4');
    expect(preview).toHaveTextContent('1 added · 1 removed · 0 edited · 2 unchanged');
    expect(preview).toHaveTextContent('Without a unique sample ID');
    await user.click(dialog.getByRole('radio', { name: 'Append' }));
    expect(preview).toHaveTextContent('Keep 3 records · Add 3 new records');
    expect(dialog.queryByRole('listitem')).toBeNull();
    await user.click(button('Cancel'));
    expect(api.putIntakeDraft).not.toHaveBeenCalled();
  });

  it('counts identical rows once per occurrence without guessing an ID or exposing cell contents', async () => {
    const user = userEvent.setup();
    api.getWorkflowSchema.mockResolvedValue({
      ...schema, sample_schema: { ...schema.sample_schema, items: {
        type: 'object', additionalProperties: false, required: ['batch', 'note'],
        properties: { batch: { type: 'string' }, note: { type: 'string' } },
      } },
    });
    api.getIntakeDraft.mockResolvedValue({ ...draft, sample_rows: [
      { row_id: 'first', cells: { batch: 'A', note: 'same' } },
      { row_id: 'second', cells: { batch: 'A', note: 'same' } },
      { row_id: 'third', cells: { batch: 'B', note: '/private/file' } },
    ] });
    mount();
    await user.click(await screen.findByRole('button', { name: 'Import TSV' }));
    await user.click(screen.getByRole('radio', { name: 'Replace all' }));
    pasteTable('batch\tnote\nB\tprivate-handle\nA\tsame' + '\nC\tother'.repeat(5));
    const preview = within(screen.getByRole('dialog')).getByRole('status');
    expect(preview).toHaveTextContent('6 added · 2 removed · 0 edited · 1 unchanged');
    expect(preview).toHaveTextContent('Added · TSV lines 2, 4, 5…');
    expect(preview).toHaveTextContent('Removed · Records 2, 3');
    expect(preview).not.toHaveTextContent(/private|third/);
    expect(api.putIntakeDraft).not.toHaveBeenCalled();
  });

  it('replaces a full table in one draft edit, preserving settings and dropping old input associations', async () => {
    const user = userEvent.setup();
    api.getWorkflowSchema.mockResolvedValue({ ...schema, limits: { ...schema.limits, max_sample_rows: 3 } });
    const config = { threads: 0 };
    const options = { audited: false };
    api.getIntakeDraft.mockResolvedValue({
      ...draft, config, options, reference_profile_revision_id: 'ref-1',
      intake: { bindings: [{ id: 'file-old' }], issues: [{ path: 'rows[0].lane_id', code: 'OLD_INPUT' }] },
      pairing_confirmation: { confirmed_at: 'yesterday' },
    });
    api.putIntakeDraft.mockImplementationOnce(async (_, body) => ({ ...draft, ...body, revision: 3 }));
    mount();
    expect(await screen.findByText('Pairing confirmed · yesterday')).toBeVisible();
    await user.type(screen.getByRole('searchbox'), 'L1');
    expect(button('Add row')).toBeDisabled();
    await user.click(button('Import TSV'));
    expect(screen.getByRole('radio', { name: 'Append' })).toBeChecked();
    pasteTable(tsv);
    expect(button('Append records')).toBeDisabled();
    expect(within(screen.getByRole('dialog')).getByRole('alert')).toHaveTextContent('No records were added');
    await user.click(screen.getByRole('radio', { name: 'Replace all' }));
    expect(screen.getByRole('dialog')).toHaveTextContent('Replace 3 records with 1 record');
    expect(screen.getByRole('dialog')).toHaveTextContent('1 added · 3 removed · 0 edited · 0 unchanged');
    expect(screen.getByRole('dialog')).toHaveTextContent('Existing file pairings will be cleared');
    expect(screen.getByText('Pairing confirmed · yesterday')).toBeVisible();
    expect(api.putIntakeDraft).not.toHaveBeenCalled();
    await user.click(button('Replace records'));
    expect(screen.queryByText(/Pairing confirmed|OLD_INPUT/)).toBeNull();
    expect(await screen.findByLabelText('Sample S4 lane_id')).toHaveValue('L4');
    await screen.findByText('Draft saved · revision 3', {}, { timeout: 2000 });
    expect(api.putIntakeDraft).toHaveBeenCalledTimes(1);
    expect(api.putIntakeDraft).toHaveBeenCalledWith('one', {
      draft_id: 'd1', base_revision: 2, contract_sha256: draft.contract_sha256, config, options, yaml_text: 'threads: 0\n',
      reference_profile_revision_id: 'ref-1',
      sample_rows: [{ row_id: expect.any(String), cells: { sample_id: 'S4', lane_id: 'L4', mode: 'basic', score: '' } }],
    });
    expect(rows.map(row => row.row_id)).not.toContain(api.putIntakeDraft.mock.calls[0][1].sample_rows[0].row_id);
    expect(api.validateWorkflow).not.toHaveBeenCalled();
    expect(api.createRun).not.toHaveBeenCalled();
  });

  it('rejects invalid tables and copied bindings, and discards the replacement on cancel', async () => {
    const user = userEvent.setup();
    api.getWorkflowSchema.mockResolvedValue({ ...schema, sample_schema: { ...schema.sample_schema, maxItems: 3 } });
    api.getIntakeDraft.mockResolvedValue({ ...draft, intake: { bindings: [{ id: 'file-old' }] } });
    mount();
    await user.click(await screen.findByRole('button', { name: 'Import TSV' }));
    await user.click(screen.getByRole('radio', { name: 'Replace all' }));
    const dialog = within(screen.getByRole('dialog'));
    for (const [text, error] of [
      ['sample_id\nS4', 'missing a required'],
      ['/local/file\nS4', 'not declared'],
      [tsv.replace('basic', 'unknown'), 'mode'],
      [tsv.replace('basic', 'extended'), 'score'],
      ['sample_id\tlane_id\tmode\tscore\nS4\tL4\tbasic\t2.5', 'integer'],
      [tsv.replace('L4', 'file-old'), 'reuses a file'],
      [tsv.replace('L4', '/local/file'), 'file paths'],
      [tsv + '\nS5\tL5\tbasic'.repeat(3), 'up to 3 records'],
    ]) {
      pasteTable(text);
      expect(dialog.getByRole('alert')).toHaveTextContent(error);
      expect(dialog.getByRole('alert')).not.toHaveTextContent('/local/file');
      expect(dialog.queryByRole('status')).toBeNull();
      expect(button('Replace records')).toBeDisabled();
    }
    pasteTable(tsv);
    expect(button('Replace records')).toBeEnabled();
    await user.click(button('Cancel'));
    expect(screen.getByLabelText('Sample 1 lane_id')).toHaveValue('L3');
    expect(screen.getByText('Draft saved · revision 2')).toBeVisible();
    await user.click(button('Import TSV'));
    expect(screen.getByRole('radio', { name: 'Append' })).toBeChecked();
    expect(screen.getByLabelText('Table with header')).toHaveValue('');
    expect(button('Append records')).toBeDisabled();
    expect(api.putIntakeDraft).not.toHaveBeenCalled();
  });

  it('can replace records that prevented the previous edit from saving', async () => {
    const user = userEvent.setup();
    api.putIntakeDraft.mockRejectedValueOnce(new ApiError(422, 'INVALID_REQUEST', 'Invalid cell'))
      .mockImplementationOnce(async (_, body) => ({ ...draft, ...body, revision: 3 }));
    mount();
    fireEvent.change(await screen.findByLabelText('Sample 1 score'), { target: { value: 'bad' } });
    await screen.findByText('Draft error · revision 2', {}, { timeout: 2000 });
    await user.click(button('Import TSV'));
    pasteTable(tsv);
    expect(button('Append records')).toBeDisabled();
    await user.click(screen.getByRole('radio', { name: 'Replace all' }));
    expect(button('Replace records')).toBeEnabled();
    await user.click(button('Replace records'));
    await screen.findByText('Draft saved · revision 3', {}, { timeout: 2000 });
    expect(api.putIntakeDraft).toHaveBeenCalledTimes(2);
    expect(api.putIntakeDraft.mock.calls[1][1]).toMatchObject({
      base_revision: 2, sample_rows: [{ cells: { sample_id: 'S4', score: '' } }],
    });
  });

  it('keeps Replace when a paste waits for the same content to finish saving', async () => {
    const user = userEvent.setup();
    let finish!: (value: unknown) => void;
    api.putIntakeDraft.mockImplementationOnce(() => new Promise(resolve => { finish = resolve; }));
    mount();
    fireEvent.change(await screen.findByLabelText('Sample 1 score'), { target: { value: '7' } });
    await screen.findByText('Draft saving · revision 2', {}, { timeout: 2000 });
    await user.click(button('Import TSV'));
    await user.click(screen.getByLabelText('Replace all'));
    pasteTable(tsv);
    expect(button('Replace records')).toBeDisabled();
    const saved = structuredClone(api.putIntakeDraft.mock.calls[0][1]);
    await act(async () => finish({ ...draft, revision: 3, sample_rows: saved.sample_rows }));
    expect(screen.getByLabelText('Replace all')).toBeChecked();
    expect(screen.getByRole('dialog')).toHaveTextContent('Replace 3 records with 1 record');
    expect(button('Replace records')).toBeEnabled();
    expect(api.putIntakeDraft).toHaveBeenCalledTimes(1);
  });

  it('requires review after a pending save and drops the table on workflow change', async () => {
    const user = userEvent.setup();
    let finish!: (value: unknown) => void;
    api.putIntakeDraft.mockImplementationOnce(() => new Promise(resolve => { finish = resolve; }));
    const router = mount();
    fireEvent.change(await screen.findByLabelText('Sample 1 score'), { target: { value: '7' } });
    await screen.findByText('Draft saving · revision 2', {}, { timeout: 2000 });
    await user.click(button('Import TSV'));
    pasteTable(tsv);
    await user.click(screen.getByRole('radio', { name: 'Replace all' }));
    expect(button('Replace records')).toBeDisabled();
    await act(async () => finish({ ...draft, revision: 3, sample_rows: [rows[0]] }));
    expect(screen.getByRole('alert')).toHaveTextContent('draft changed');
    expect(screen.queryByLabelText('Change examples')).toBeNull();
    await user.click(button('Review again'));
    expect(screen.getByRole('dialog')).toHaveTextContent('Keep 1 record · Add 1 new record');
    await user.click(screen.getByRole('radio', { name: 'Replace all' }));
    expect(screen.getByRole('dialog')).toHaveTextContent('1 added · 1 removed · 0 edited · 0 unchanged');
    api.getIntakeDraft.mockResolvedValueOnce({ ...draft, workflow_id: 'two', pack_id: 'two', draft_id: 'd2' });
    await act(() => router.navigate('/workflows/two/new-run'));
    await screen.findByRole('button', { name: 'Locate in d2' });
    expect(screen.queryByRole('dialog')).toBeNull();
    await user.click(button('Import TSV'));
    expect(screen.getByLabelText('Table with header')).toHaveValue('');
    expect(api.putIntakeDraft).toHaveBeenCalledTimes(1);
  });

  it('drops a late snapshot when the user returns to edit inputs', async () => {
    const user = userEvent.setup();
    let finish!: (value: unknown) => void;
    api.validateWorkflow.mockImplementationOnce(() => new Promise(resolve => { finish = resolve; }));
    mount();
    await user.click(await screen.findByRole('button', { name: 'Review' }));
    await user.click(button('Prepare run'));
    expect(button('Checking…')).toBeDisabled();
    await user.click(button('Edit inputs'));
    await act(async () => finish(checked));
    await user.click(button('Review'));
    expect(button('Prepare run')).toBeEnabled();
    expect(screen.queryByText('Checked input details')).toBeNull();
    expect(api.createRun).not.toHaveBeenCalled();
  });

  it('keeps preview available after an execution permission denial', async () => {
    const user = userEvent.setup();
    api.validateWorkflow.mockResolvedValueOnce(checked)
      .mockResolvedValueOnce({ ...checked, snapshot_id: null, snapshot_sha256: null });
    api.createRun.mockRejectedValueOnce(new ApiError(403, 'SCOPE_INSUFFICIENT', 'Access denied.'));
    mount();
    await user.click(await screen.findByRole('button', { name: 'Review' }));
    await user.click(button('Prepare run'));
    expect(await screen.findByText(/You can still use Check only/)).toBeVisible();
    await user.click(screen.getByText('Check without saving a copy'));
    await user.click(button('Check only'));
    expect(await screen.findByText('Check passed · No copy saved')).toBeVisible();
    expect(api.validateWorkflow.mock.calls.map(([, request]) => request.mode)).toEqual(['issue_snapshot', 'shadow']);
    expect(api.createRun).toHaveBeenCalledTimes(1);
    expect(runs.triggerPreflight).not.toHaveBeenCalled();
  });

  it('keeps an unconfirmed creation through a denied retry and a read-only check', async () => {
    const user = userEvent.setup();
    api.validateWorkflow.mockResolvedValueOnce(checked)
      .mockResolvedValueOnce({ ...checked, snapshot_id: null, snapshot_sha256: null });
    api.createRun.mockRejectedValueOnce(new TypeError('Lost reply'))
      .mockRejectedValueOnce(new ApiError(403, 'SCOPE_INSUFFICIENT', 'Retry denied.'))
      .mockResolvedValueOnce(created);
    mount();
    await user.click(await screen.findByRole('button', { name: 'Review' }));
    await user.click(button('Prepare run'));
    await user.click(await screen.findByRole('button', { name: 'Retry preparation' }));
    expect(await screen.findByText('Retry denied.')).toBeVisible();
    await user.click(screen.getByText('Check without saving a copy'));
    await user.click(button('Check only'));
    expect(await screen.findByText('Check passed · No copy saved')).toBeVisible();
    expect(api.createRun).toHaveBeenCalledTimes(2);
    expect(runs.triggerPreflight).not.toHaveBeenCalled();
    await user.click(button('Retry preparation'));
    await screen.findByText('Run opened');
    expect(api.validateWorkflow.mock.calls.map(([, request]) => request.mode)).toEqual(['issue_snapshot', 'shadow']);
    const original = api.createRun.mock.calls[0];
    expect(api.createRun.mock.calls).toEqual([original, original, original]);
    expect(runs.triggerPreflight).toHaveBeenCalledTimes(1);
  });

  it('keeps warnings visible before preparation and requires a new check after a rejected creation', async () => {
    const user = userEvent.setup();
    api.validateWorkflow.mockResolvedValue({
      ...checked,
      issues: [{ severity: 'warning', code: 'CHECK_NAME', path: 'samples[1].sample_id', message: 'Review this sample name.' }],
    });
    api.createRun.mockRejectedValueOnce(new ApiError(409, 'SNAPSHOT_STALE', 'The checked inputs expired.'));
    mount();
    await user.click(await screen.findByRole('button', { name: 'Review' }));
    await user.dblClick(button('Prepare run'));
    expect(await screen.findByText('Review this sample name.')).toBeVisible();
    expect(api.createRun).not.toHaveBeenCalled();
    await user.click(button('Continue preparation'));
    expect(await screen.findByText('The checked inputs expired.')).toBeVisible();
    expect(screen.queryByRole('button', { name: 'Continue preparation' })).toBeNull();
    expect(screen.queryByText('Checked input details')).toBeNull();
    expect(button('Prepare run')).toBeEnabled();
    expect(api.validateWorkflow).toHaveBeenCalledTimes(1);
    expect(api.createRun).toHaveBeenCalledTimes(1);
    expect(api.createRun).toHaveBeenCalledWith('one', { snapshot_id: 'id', snapshot_sha256: checked.snapshot_sha256, create_key: expect.any(String) });
    await user.click(button('Prepare run'));
    expect(await screen.findByRole('button', { name: 'Continue preparation' })).toBeEnabled();
    expect(api.validateWorkflow).toHaveBeenCalledTimes(2);
    expect(api.createRun).toHaveBeenCalledTimes(1);
    expect(runs.triggerPreflight).not.toHaveBeenCalled();
  });

  it('offers pairing after a 409 without freezing the draft or creating a run', async () => {
    const user = userEvent.setup();
    api.validateWorkflow.mockRejectedValueOnce(new ApiError(409, 'PAIRING_CONFIRMATION_REQUIRED', 'Confirm the pairs.'));
    mount();
    await user.click(await screen.findByRole('button', { name: 'Review' }));
    await user.click(button('Prepare run'));
    expect(await screen.findByText('Confirm the pairs.')).toBeVisible();
    expect(button('Prepare run')).toBeDisabled();
    expect(screen.getByText('Draft saved · revision 2')).toBeVisible();
    await user.click(button('Edit inputs'));
    expect(button('Scan files & confirm pairs')).toBeEnabled();
    expect(api.createRun).not.toHaveBeenCalled();
  });

  it('reuses a request after an uncertain creation and skips preflight for an already planned run', async () => {
    const user = userEvent.setup();
    api.validateWorkflow.mockResolvedValue(checked);
    api.createRun.mockRejectedValueOnce(new ApiError(504, 'TIMEOUT', 'No reply.'))
      .mockResolvedValueOnce({ run: { ...created.run, state: 'planned', revision: 3 } });
    const router = mount();
    await user.click(await screen.findByRole('button', { name: 'Review' }));
    await user.click(button('Prepare run'));
    expect(await screen.findByText('No reply.')).toBeVisible();
    expect(screen.getByRole('link', { name: 'Check Runs' })).toHaveAttribute('href', '/runs');
    expect(api.createRun).toHaveBeenCalledTimes(1);
    await user.click(button('Retry preparation'));
    await screen.findByText('Run opened');
    expect(router.state.location.pathname).toBe('/runs/first');
    expect(api.validateWorkflow).toHaveBeenCalledTimes(1);
    expect(api.createRun).toHaveBeenCalledTimes(2);
    expect(api.createRun.mock.calls[1]).toEqual(api.createRun.mock.calls[0]);
    expect(runs.triggerPreflight).not.toHaveBeenCalled();
  });

  it('does not navigate to an old workflow run when creation resolves after switching', async () => {
    const user = userEvent.setup();
    let resolveRun!: (response: unknown) => void;
    api.createRun.mockImplementation(() => new Promise((resolve) => { resolveRun = resolve; }));
    api.validateWorkflow.mockResolvedValue(checked);
    const router = mount();
    await user.click(await screen.findByRole('button', { name: 'Review' }));
    await user.click(button('Prepare run'));
    expect(api.createRun).toHaveBeenCalledTimes(1);
    api.getIntakeDraft.mockResolvedValueOnce({ ...draft, workflow_id: 'two', pack_id: 'two', draft_id: 'd2' });
    await act(() => router.navigate('/workflows/two/new-run'));
    await screen.findByRole('button', { name: 'Locate in d2' });
    await act(async () => resolveRun({ run: { run_id: 'old', workflow_id: 'one', state: 'created', revision: 1 } }));
    expect(runs.triggerPreflight).not.toHaveBeenCalled();
    expect(router.state.location.pathname).toBe('/workflows/two/new-run');
    expect(button('Inputs')).toHaveAttribute('aria-current', 'page');
  });
});

describe('local copy export confirmation and collision preservation', () => {
  const collidingSchema = {
    ...schema,
    config_schema: {
      $schema: SUPPORTED_SCHEMA_DIALECT,
      type: 'object',
      additionalProperties: false,
      properties: {
        count: {
          type: 'object',
          title: 'Count settings',
          properties: { limit: { type: 'integer', title: 'Nested limit', minimum: 1 } },
        },
        count_limit: { type: 'integer', title: 'Count limit', minimum: 1 },
      },
      'x-helixweave-parameters': [
        { name: 'count', group: 'Execution', status: 'editable' },
        { name: 'count_limit', group: 'Execution', status: 'editable' },
      ],
    },
  };
  const collidingDraft = {
    ...draft,
    config: { count: { limit: 7 }, count_limit: 9 },
  };

  async function readCapturedBlob(blob: Blob): Promise<Record<string, unknown>> {
    const text = await new Promise<string>((resolve, reject) => {
      const reader = new FileReader();
      reader.onload = () => resolve(String(reader.result));
      reader.onerror = () => reject(reader.error);
      reader.readAsText(blob);
    });
    return JSON.parse(text) as Record<string, unknown>;
  }

  it('exports immediately when there are no invalid inputs, and warns with jump + preserved edits when an input is invalid', async () => {
    const user = userEvent.setup();
    const blobs: Blob[] = [];
    const origCreate = URL.createObjectURL;
    const origRevoke = URL.revokeObjectURL;
    URL.createObjectURL = vi.fn((obj: Blob | MediaSource) => {
      if (obj instanceof Blob) blobs.push(obj);
      return 'blob:mock';
    });
    URL.revokeObjectURL = vi.fn();
    const clickSpy = vi.spyOn(HTMLAnchorElement.prototype, 'click').mockImplementation(() => undefined);

    try {
      api.getWorkflowSchema.mockResolvedValue(collidingSchema);
      api.getIntakeDraft.mockResolvedValue(collidingDraft);
      api.putIntakeDraft.mockImplementation(async (_, body) => ({ ...collidingDraft, config: body.config, revision: 3 }));
      mount();

      // Clean export completes immediately without any dialog.
      await user.click(await screen.findByRole('button', { name: 'Export local copy' }));
      expect(screen.queryByRole('dialog')).toBeNull();
      expect(blobs).toHaveLength(1);
      expect((await readCapturedBlob(blobs[0])).workbench).toMatchObject({ config: { count: { limit: 7 }, count_limit: 9 } });

      // Edit count.limit 7 -> 8, then enter invalid 3.5 into count_limit before autosave.
      await user.click(button('Workflow settings'));
      const countRow = document.querySelector<HTMLElement>('[data-catalog-param="count"]')!;
      const flatRow = document.querySelector<HTMLElement>('[data-catalog-param="count_limit"]')!;
      const countInput = within(countRow).getByRole('spinbutton');
      const flatInput = within(flatRow).getByRole('spinbutton');
      fireEvent.input(countInput, { target: { value: '8' } });
      fireEvent.input(flatInput, { target: { value: '3.5' } });
      expect(screen.getByLabelText('Changed settings')).toHaveTextContent('Count settings = {"limit":8}');
      expect(screen.getByLabelText('Changed settings')).toHaveTextContent('Count limit = Invalid input (not saved)');
      expect(button('Export JSON')).toBeDisabled();

      // Clicking Export local copy opens confirmation instead of downloading silently.
      await user.click(button('Export local copy'));
      const dialog = screen.getByRole('dialog', { name: 'Some edits may be missing from this copy.' });
      expect(dialog).toHaveTextContent('Count limit (count_limit)');
      expect(dialog).toHaveTextContent('"3.5"');
      expect(dialog).toHaveTextContent('keeps the last saved value (9)');
      expect(blobs).toHaveLength(1);

      // Cancel keeps edits intact without downloading.
      await user.click(within(dialog).getByRole('button', { name: 'Cancel' }));
      expect(screen.queryByRole('dialog')).toBeNull();
      expect(blobs).toHaveLength(1);
      expect(countInput).toHaveValue(8);
      expect(flatInput).toHaveValue(3.5);

      // Export anyway downloads with count.limit=8 preserved (not 7) and raw text recorded.
      await user.click(button('Export local copy'));
      await user.click(within(screen.getByRole('dialog')).getByRole('button', { name: 'Export anyway' }));
      expect(blobs).toHaveLength(2);
      const exported = await readCapturedBlob(blobs[1]);
      expect(exported.workbench).toMatchObject({ config: { count: { limit: 8 }, count_limit: 9 } });
      expect(exported.invalid_inputs).toEqual({ root_count_limit: '3.5' });

      // Continue editing valid count.limit 8 -> 10 while count_limit holds 3.5: zero PUTs, keeps 3.5 and exports 10/9.
      fireEvent.input(countInput, { target: { value: '10' } });
      expect(flatInput).toHaveValue(3.5);
      expect(api.putIntakeDraft).not.toHaveBeenCalled();
      await user.click(button('Export local copy'));
      await user.click(within(screen.getByRole('dialog')).getByRole('button', { name: 'Export anyway' }));
      expect(blobs).toHaveLength(3);
      const continued = await readCapturedBlob(blobs[2]);
      expect(continued.workbench).toMatchObject({ config: { count: { limit: 10 }, count_limit: 9 } });
      expect(continued.invalid_inputs).toEqual({ root_count_limit: '3.5' });

      // Collapse settings, click Export local copy, then Review setting -> re-opens and focuses count_limit.
      await user.click(button('Workflow settings'));
      await user.click(button('Export local copy'));
      await user.click(within(screen.getByRole('dialog')).getByRole('button', { name: 'Review setting' }));
      expect(screen.queryByRole('dialog')).toBeNull();
      expect(flatInput).toHaveFocus();
      expect(countInput).toHaveValue(10);
      expect(flatInput).toHaveValue(3.5);

      // Fix count_limit to 12, save, and verify clean direct export.
      fireEvent.input(flatInput, { target: { value: '12' } });
      await screen.findByText('Draft saved · revision 3', {}, { timeout: 2000 });
      await user.click(button('Export local copy'));
      expect(screen.queryByRole('dialog')).toBeNull();
      expect(blobs).toHaveLength(4);
      expect((await readCapturedBlob(blobs[3])).workbench).toMatchObject({ config: { count: { limit: 10 }, count_limit: 12 } });
    } finally {
      clickSpy.mockRestore();
      URL.createObjectURL = origCreate;
      URL.revokeObjectURL = origRevoke;
    }
  });

  it('isolates same-group nested/underscore siblings, non-catalog nested fields, array items, and execution options on export and focus', async () => {
    const user = userEvent.setup();
    const blobs: Blob[] = [];
    const origCreate = URL.createObjectURL;
    const origRevoke = URL.revokeObjectURL;
    URL.createObjectURL = vi.fn((obj: Blob | MediaSource) => {
      if (obj instanceof Blob) blobs.push(obj);
      return 'blob:mock';
    });
    URL.revokeObjectURL = vi.fn();
    const clickSpy = vi.spyOn(HTMLAnchorElement.prototype, 'click').mockImplementation(() => undefined);

    try {
      // 1. Non-catalog schema with nested count.limit (no count_limit sibling) + execution option capacity & levels array.
      const nonCatalogSchema = {
        ...schema,
        config_schema: {
          $schema: SUPPORTED_SCHEMA_DIALECT,
          type: 'object',
          properties: {
            count: { type: 'object', properties: { limit: { type: 'integer' } } },
          },
        },
        option_schema: {
          $schema: SUPPORTED_SCHEMA_DIALECT,
          type: 'object',
          properties: {
            capacity: { type: 'integer', title: 'Capacity' },
            levels: { type: 'array', items: { type: 'integer' } },
          },
        },
      };
      api.getWorkflowSchema.mockResolvedValue(nonCatalogSchema);
      api.getIntakeDraft.mockResolvedValue({
        ...draft,
        config: { count: { limit: 7 } },
        options: { capacity: 4, levels: [10, 20] },
      });
      const firstMount = mount();
      await user.click(await screen.findByRole('button', { name: 'Workflow settings' }));

      const nonCatalogLimit = document.querySelector<HTMLInputElement>('[data-field-path=\'["count","limit"]\'] input')!;
      fireEvent.input(nonCatalogLimit, { target: { value: '3.5' } });
      await user.click(button('Export local copy'));
      let dialog = screen.getByRole('dialog', { name: 'Some edits may be missing from this copy.' });
      expect(dialog).toHaveTextContent('count.limit');
      expect(dialog).not.toHaveTextContent('count_limit');
      expect(dialog).toHaveTextContent('keeps the last saved value (7)');
      await user.click(within(dialog).getByRole('button', { name: 'Review setting' }));
      expect(nonCatalogLimit).toHaveFocus();

      // Fix count.limit, then test execution option capacity and array item focus.
      fireEvent.input(nonCatalogLimit, { target: { value: '8' } });
      const capacityInput = document.querySelector<HTMLInputElement>('[data-field-path=\'["capacity"]\'] input')!;
      fireEvent.input(capacityInput, { target: { value: '3.5' } });
      await user.click(button('Workflow settings'));
      await user.click(button('Export local copy'));
      dialog = screen.getByRole('dialog', { name: 'Some edits may be missing from this copy.' });
      expect(dialog).toHaveTextContent('Capacity (capacity)');
      await user.click(within(dialog).getByRole('button', { name: 'Review setting' }));
      expect(capacityInput).toHaveFocus();

      fireEvent.input(capacityInput, { target: { value: '6' } });
      const level1Input = document.querySelector<HTMLInputElement>('[data-field-path=\'["levels","1"]\'] input')!;
      fireEvent.input(level1Input, { target: { value: '2.5' } });
      await user.click(button('Export local copy'));
      dialog = screen.getByRole('dialog', { name: 'Some edits may be missing from this copy.' });
      expect(dialog).toHaveTextContent('levels.1');
      await user.click(within(dialog).getByRole('button', { name: 'Review setting' }));
      expect(level1Input).toHaveFocus();
      expect(firstMount).toBeDefined();
    } finally {
      clickSpy.mockRestore();
      URL.createObjectURL = origCreate;
      URL.revokeObjectURL = origRevoke;
    }
  });
});

describe('single-row pairing completion and friendly validation', () => {
  const bulkSchema = {
    ...schema,
    sample_schema: {
      $schema: SUPPORTED_SCHEMA_DIALECT,
      type: 'array',
      minItems: 1,
      items: {
        type: 'object',
        additionalProperties: false,
        required: ['sample_id', 'fastq_1', 'strandedness', 'library_id', 'lane_id', 'layout', 'reference_id'],
        properties: {
          sample_id: { type: 'string', pattern: '^[A-Za-z0-9_. -]{1,255}$' },
          fastq_1: { type: 'string', minLength: 1, pattern: '^([\\S\\s]*\\/)?[^\\s\\/]+\\.f(ast)?q(\\.gz)?$' },
          fastq_2: { type: 'string', anyOf: [{ minLength: 1, pattern: '^([\\S\\s]*\\/)?[^\\s\\/]+\\.f(ast)?q(\\.gz)?$' }, { const: '' }] },
          strandedness: { type: 'string', enum: ['forward', 'reverse', 'unstranded', 'auto'] },
          library_id: { type: 'string', pattern: '^[A-Za-z0-9][A-Za-z0-9_.-]{0,127}$' },
          lane_id: { type: 'string', pattern: '^[A-Za-z0-9][A-Za-z0-9_.-]{0,127}$' },
          layout: { type: 'string', enum: ['SE', 'PE'] },
          reference_id: { type: 'string', pattern: '^[A-Za-z0-9][A-Za-z0-9_.-]{0,127}$' },
        },
      },
    },
  };

  it('completes a single unambiguous paired sample cleanly and retains explicit values and pairing on reopen', async () => {
    const user = userEvent.setup();
    let serverDraft = {
      ...draft,
      revision: 0,
      sample_rows: [] as Array<{ row_id: string; cells: Record<string, string> }>,
      intake: {},
      pairing_confirmation: null as Record<string, unknown> | null,
    };
    const confirmation = {
      scan_id: 'scan-bulk',
      pairing_proposal_id: 'prop-bulk',
      confirmed_at: '2026-12-18T10:00:00Z',
      proposal_digest: 'b'.repeat(64),
    };
    const bindings = [
      { id: 'f1', kind: 'local', relative_path: 'S1_R1.fastq.gz' },
      { id: 'f2', kind: 'local', relative_path: 'S1_R2.fastq.gz' },
    ];
    api.getWorkflowSchema.mockResolvedValue(bulkSchema);
    api.getIntakeDraft.mockImplementation(async () => structuredClone(serverDraft));
    api.putIntakeDraft.mockImplementation(async (_wf: string, body: Record<string, unknown>) => {
      if (Array.isArray(body.commands)) {
        serverDraft = {
          ...serverDraft,
          revision: serverDraft.revision + 1,
          sample_rows: [{ row_id: 'scan-prop-bulk-0', cells: { sample_id: 'S1', fastq_1: 'f1', fastq_2: 'f2', layout: 'PE' } }],
          intake: { bindings },
          pairing_confirmation: confirmation,
        };
      } else {
        serverDraft = {
          ...serverDraft,
          revision: serverDraft.revision + 1,
          sample_rows: body.sample_rows as typeof serverDraft.sample_rows,
        };
      }
      return structuredClone(serverDraft);
    });
    api.listCompatibleReferenceProfiles.mockResolvedValue({
      profiles: [{ reference_profile_revision_id: 'GRCh38-v1', name: 'Human GRCh38', ready: true }],
      next_cursor: null,
      complete: true,
    });
    scans.listIntakeScanRoots.mockResolvedValue({ roots: [{ root_id: 'input', display_name: 'Inputs' }] });
    scans.createIntakeScan.mockResolvedValue({
      scan_id: 'scan-bulk',
      files: [
        { file_ref: 'f1', display_path: 'S1_R1.fastq.gz', size_bytes: 120, mtime: '2026-12-18T00:00:00Z' },
        { file_ref: 'f2', display_path: 'S1_R2.fastq.gz', size_bytes: 120, mtime: '2026-12-18T00:00:00Z' },
      ],
      pairing_proposal: {
        schema_version: 'pairing-proposal-v1',
        scan_id: 'scan-bulk',
        proposal_id: 'prop-bulk',
        draft_id: serverDraft.draft_id,
        base_revision: 0,
        contract_sha256: serverDraft.contract_sha256,
        proposal_digest: 'b'.repeat(64),
        created_at: '2026-12-18T00:00:00Z',
        expires_at: '2026-12-18T00:05:00Z',
        issues: [],
        entries: [{ operation: 'add', row_id: null, cells: { sample_id: 'S1', fastq_1: 'f1', fastq_2: 'f2', layout: 'PE' } }],
      },
    });

    const firstRender = mount();
    await user.click(await screen.findByRole('button', { name: 'Scan files & confirm pairs' }, { timeout: 3000 }));
    await user.selectOptions(screen.getByLabelText('Controlled intake root'), await screen.findByRole('option', { name: 'Inputs' }, { timeout: 3000 }));
    await user.click(button('Scan & Propose Pairs'));
    await screen.findByRole('heading', { name: /Suggested draft completions/ }, { timeout: 3000 });

    const libInput = screen.getByLabelText(/^library_id/);
    await waitFor(() => expect(screen.getByLabelText(/^reference_id/)).toHaveValue('GRCh38-v1'));
    await user.clear(libInput);
    await user.type(libInput, 'lab-lib-01');
    await user.click(button('Apply Confirmed Pairs'));

    expect(await screen.findByText('Draft saved · revision 2', {}, { timeout: 3000 })).toBeVisible();
    expect(screen.queryByRole('region', { name: 'Input issues' })).toBeNull();
    expect(screen.getByText(/Pairing confirmed/)).toBeVisible();
    expect(screen.getByLabelText('Sample S1 library_id')).toHaveValue('lab-lib-01');
    expect(screen.getByLabelText('Sample S1 lane_id')).toHaveValue('local-lane-1');
    expect(screen.getByLabelText('Sample S1 reference_id')).toHaveValue('GRCh38-v1');
    expect(screen.getByLabelText('Sample S1 strandedness')).toHaveValue('auto');
    expect(api.createRun).not.toHaveBeenCalled();

    // Reopen fresh route against saved server draft.
    await act(() => firstRender.navigate('/runs/other'));
    cleanup();
    mount();
    expect(await screen.findByText('Draft saved · revision 2', {}, { timeout: 3000 })).toBeVisible();
    expect(screen.getByText(/Pairing confirmed/)).toBeVisible();
    expect(screen.getByLabelText('Sample S1 library_id')).toHaveValue('lab-lib-01');
    expect(screen.getByLabelText('Sample S1 lane_id')).toHaveValue('local-lane-1');
    expect(screen.getByLabelText('Sample S1 reference_id')).toHaveValue('GRCh38-v1');
    expect(screen.getByLabelText('Sample S1 strandedness')).toHaveValue('auto');
    expect(api.createRun).not.toHaveBeenCalled();
    await user.click(button('Review'));
    for (const binding of bindings) expect(screen.getByRole('cell', { name: binding.relative_path })).toBeVisible();
    api.validateWorkflow.mockResolvedValueOnce({ valid: true, issues: [] });
    await user.click(screen.getByText('Check without saving a copy'));
    await user.click(button('Check only'));
    await waitFor(() => expect(api.validateWorkflow).toHaveBeenCalledWith('one', expect.objectContaining({
      samples: [expect.objectContaining({ fastq_1: 'f1', fastq_2: 'f2' })],
    })));
  });

  it('shows field name and next step with regex tucked in details when completions cannot be auto-decided', async () => {
    const user = userEvent.setup();
    const noAutoSchema = {
      ...bulkSchema,
      sample_schema: {
        ...bulkSchema.sample_schema,
        items: {
          ...bulkSchema.sample_schema.items,
          properties: {
            ...bulkSchema.sample_schema.items.properties,
            strandedness: { type: 'string', enum: ['forward', 'reverse', 'unstranded'] },
          },
        },
      },
    };
    api.getWorkflowSchema.mockResolvedValue(noAutoSchema);
    api.getIntakeDraft.mockResolvedValue({
      ...draft,
      revision: 1,
      sample_rows: [{
        row_id: 'scan-p1-0',
        cells: { sample_id: 'S1', fastq_1: 'f1', fastq_2: 'f2', layout: 'PE' },
      }],
      intake: {
        bindings: [
          { id: 'f1', kind: 'local', relative_path: 'S1_R1.fastq.gz' },
          { id: 'f2', kind: 'local', relative_path: 'S1_R2.fastq.gz' },
        ],
      },
      pairing_confirmation: { scan_id: 's1', confirmed_at: '2026-12-18T10:00:00Z' },
    });

    mount();
    expect(await screen.findByText('Record 1 · library_id is required.')).toBeVisible();
    expect(screen.getByText('Record 1 · lane_id is required.')).toBeVisible();
    expect(screen.getByText('Record 1 · reference_id is required.')).toBeVisible();
    expect(screen.getByText('Record 1 · strandedness is required.')).toBeVisible();
    expect(screen.queryByText(/must match pattern/)).toBeNull();
    expect(screen.getAllByText('Technical details').length).toBeGreaterThanOrEqual(3);
    expect(screen.getByText(/Focus this cell and click Choose reference/)).toBeVisible();

    await user.click(button('Focus samples[0].strandedness'));
    await waitFor(() => expect(screen.getByLabelText('Sample S1 strandedness')).toHaveFocus());
    expect(screen.getByRole('button', { name: 'reverse' })).toBeVisible();
    expect(api.createRun).not.toHaveBeenCalled();
  });

  it.each(['first page', 'later page', 'different scan', 'missing file'])('resolves input_file for confirmation and review on %s', async (scenario) => {
    const user = userEvent.setup();
    const genericSchema = {
      ...schema,
      contract_sha256: 'e'.repeat(64),
      config_schema: {
        $schema: 'https://json-schema.org/draft/2020-12/schema',
        type: 'object',
        additionalProperties: false,
        properties: {},
      },
      sample_schema: {
        $schema: 'https://json-schema.org/draft/2020-12/schema',
        type: 'array',
        minItems: 1,
        'x-helixweave-path-columns': ['input_file'],
        items: {
          type: 'object',
          additionalProperties: false,
          required: ['sample', 'input_file'],
          properties: {
            sample: { type: 'string' },
            input_file: { type: 'string', minLength: 1, pattern: '\\.tsv$' },
          },
        },
      },
    };
    let serverDraft = {
      ...draft,
      contract_sha256: genericSchema.contract_sha256,
      revision: 0,
      config: {},
      sample_rows: [] as Array<{ row_id: string; cells: Record<string, string> }>,
      intake: { rows: [] as Array<{ row_id: string; sample_id: string }>, bindings: [] as Array<{ id: string; kind: string; relative_path: string }>, issues: [] },
      pairing_confirmation: null as null | { scan_id: string; pairing_proposal_id: string; confirmed_at: string; proposal_digest: string },
    };
    api.getWorkflowSchema.mockResolvedValue(genericSchema);
    api.getIntakeDraft.mockImplementation(async () => structuredClone(serverDraft));
    api.putIntakeDraft.mockImplementation(async (_wf: string, body: Record<string, unknown>) => {
      const cmds = body.commands as Array<{ type: string; pairing_proposal_id?: string; proposal_digest?: string }> | undefined;
      if (cmds?.some((cmd) => cmd.type === 'apply_pairing')) {
        serverDraft = {
          ...serverDraft,
          revision: serverDraft.revision + 1,
          sample_rows: [{ row_id: 'scan-prop-tsv-0', cells: { sample: 'a', input_file: 'file-tsv-1' } }],
          intake: {
            rows: [{ row_id: 'scan-prop-tsv-0', sample_id: 'a' }],
            bindings: [{ id: 'file-tsv-1', kind: 'local', relative_path: 'a.tsv' }],
            issues: [],
          },
          pairing_confirmation: {
            scan_id: 'scan-tsv',
            pairing_proposal_id: 'prop-tsv',
            confirmed_at: '2026-12-21T00:00:00Z',
            proposal_digest: 'd'.repeat(64),
          },
        };
      } else {
        serverDraft = {
          ...serverDraft,
          revision: serverDraft.revision + 1,
          sample_rows: body.sample_rows as typeof serverDraft.sample_rows,
          pairing_confirmation: null,
        };
      }
      return structuredClone(serverDraft);
    });
    api.validateWorkflow.mockResolvedValue({
      valid: true,
      issues: [],
      snapshot_id: 'snap-tsv-1',
      snapshot_sha256: 'f'.repeat(64),
    });
    api.createRun.mockResolvedValue({
      run: { run_id: 'run-tsv-1', workflow_id: 'one', state: 'created', revision: 1 },
    });
    scans.listIntakeScanRoots.mockResolvedValue({ roots: [{ root_id: 'intake', display_name: 'Lab TSV Root' }] });
    const selectedPage = {
      scan_id: 'scan-tsv', next_cursor: null,
      files: [{ file_ref: 'file-tsv-1', display_path: 'a.tsv', size_bytes: 42, mtime: '2026-12-21T00:00:00Z' }],
      pairing_proposal: {
        schema_version: 'pairing-proposal-v1',
        scan_id: 'scan-tsv',
        proposal_id: 'prop-tsv',
        draft_id: serverDraft.draft_id,
        base_revision: 0,
        contract_sha256: serverDraft.contract_sha256,
        proposal_digest: 'd'.repeat(64),
        created_at: '2026-12-21T00:00:00Z',
        expires_at: '2026-12-21T00:05:00Z',
        issues: [],
        entries: [{ operation: 'add', row_id: null, cells: { sample: 'a', input_file: 'file-tsv-1' } }],
      },
    };
    if (scenario !== 'first page') {
      scans.createIntakeScan.mockResolvedValueOnce({
        ...selectedPage, next_cursor: scenario === 'missing file' ? null : 'prop-tsv.100',
        files: [{ file_ref: 'other', display_path: 'readme.txt' }],
      });
    }
    scans.createIntakeScan.mockResolvedValue(scenario === 'different scan'
      ? { ...selectedPage, scan_id: 'expired' } : selectedPage);

    mount();
    expect(await screen.findByText('input_file', {}, { timeout: 3000 })).toBeVisible();
    expect(screen.queryByText(/^R1\b/)).toBeNull();
    expect(screen.queryByText('fastq_1')).toBeNull();

    await user.click(await screen.findByRole('button', { name: 'Select files' }, { timeout: 3000 }));
    await user.selectOptions(screen.getByLabelText('Controlled intake root'), await screen.findByRole('option', { name: 'Lab TSV Root' }, { timeout: 3000 }));
    await user.click(button('Scan folder'));
    if (scenario === 'different scan' || scenario === 'missing file') {
      expect(await screen.findByText(/Scan failed/)).toBeVisible();
      expect(screen.queryByRole('button', { name: 'Add files to draft' })).toBeNull();
      return;
    }
    expect((await screen.findByText('input_file=a.tsv')).closest('li')).toHaveTextContent('sample=a');
    expect(screen.queryByText(/file-tsv-1/)).toBeNull();
    expect(scans.createIntakeScan).toHaveBeenCalledTimes(scenario === 'first page' ? 1 : 2);
    if (scenario === 'later page') {
      expect(scans.createIntakeScan).toHaveBeenLastCalledWith({ ...scans.createIntakeScan.mock.calls[0][0], cursor: 'prop-tsv.100' });
    }
    await user.click(button('Add files to draft'));

    expect(await screen.findByText('Draft saved · revision 1', {}, { timeout: 3000 })).toBeVisible();
    expect(screen.queryByRole('region', { name: 'Input issues' })).toBeNull();
    expect(screen.getByLabelText('Sample a input_file')).toHaveValue('file-tsv-1');
    expect(screen.queryByLabelText(/R1/)).toBeNull();

    // Switch to Review and prepare run — header still shows input_file, payload keeps opaque handle.
    await user.click(button('Review'));
    expect(screen.getByRole('columnheader', { name: 'input_file' })).toBeVisible();
    expect(screen.getByRole('cell', { name: 'a.tsv' })).toBeVisible();
    expect(screen.queryByRole('columnheader', { name: /R1|fastq_1/ })).toBeNull();
    await user.click(button('Prepare run'));
    await waitFor(() => expect(api.validateWorkflow).toHaveBeenCalledWith('one', expect.objectContaining({
      mode: 'issue_snapshot',
      samples: [{ sample: 'a', input_file: 'file-tsv-1' }],
    })));
    await waitFor(() => expect(api.createRun).toHaveBeenCalledWith('one', expect.objectContaining({
      snapshot_id: 'snap-tsv-1',
      snapshot_sha256: 'f'.repeat(64),
    })));
  });
});
