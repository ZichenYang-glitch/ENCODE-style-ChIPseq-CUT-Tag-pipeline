import { beforeEach, describe, expect, it, vi } from 'vitest';
import { ApiError } from './fetcher';
import {
  createGeneratedAgentClient,
  createGeneratedRunClient,
  createGeneratedWorkflowClient,
} from './generated-client-adapters';
import {
  getWorkflow,
  getWorkflowSchema,
  listWorkflows,
  validateWorkflow,
} from './generated/workflows/workflows';
import { getRun, startRun } from './generated/runs/runs';
import { triggerPreflight } from './generated/preflight/preflight';
import { chatWithWorkflowAgent } from './agentClient';

vi.mock('./generated/workflows/workflows', () => ({
  getWorkflow: vi.fn(),
  getWorkflowSchema: vi.fn(),
  listWorkflows: vi.fn(),
  validateWorkflow: vi.fn(),
}));
vi.mock('./generated/runs/runs', () => ({
  cancelRun: vi.fn(),
  createRun: vi.fn(),
  getRun: vi.fn(),
  startRun: vi.fn(),
  listRunEvents: vi.fn(),
  listRunLogs: vi.fn(),
}));
vi.mock('./generated/preflight/preflight', () => ({
  triggerPreflight: vi.fn(),
}));
vi.mock('./agentClient', () => ({
  chatWithWorkflowAgent: vi.fn(),
}));

describe('generated client adapters', () => {
  beforeEach(() => {
    vi.clearAllMocks();
  });

  it('normalizes optional workflow transport fields', async () => {
    vi.mocked(listWorkflows).mockResolvedValue({
      ok: true,
      workflows: [
        {
          metadata: {
            workflow_id: 'encode',
            name: 'ENCODE',
            version: '1.0.0',
          },
          schema_version: '1.0.0',
          capabilities: {},
          upstream_identity: null,
          availability: {
            authoring: 'available',
            execution: 'available',
            reason_code: 'WORKFLOW_EXECUTION_READY',
          },
        },
      ],
    });

    const response = await createGeneratedWorkflowClient().listWorkflows();

    expect(response).toEqual({
      ok: true,
      workflows: [
        {
          metadata: {
            workflow_id: 'encode',
            name: 'ENCODE',
            version: '1.0.0',
            description: '',
            engines: [],
            tags: [],
          },
          capabilities: { supports: [] },
          schema_version: '1.0.0',
          upstream_identity: null,
          availability: {
            authoring: 'available',
            execution: 'available',
            reason_code: 'WORKFLOW_EXECUTION_READY',
          },
        },
      ],
      issues: [],
    });
  });

  it('uses the generated workflow detail operation', async () => {
    vi.mocked(getWorkflow).mockResolvedValue({
      ok: true,
      workflow_id: 'bulk-rnaseq',
      workflow: {
        metadata: {
          workflow_id: 'bulk-rnaseq',
          name: 'Bulk RNA-seq',
          version: '0.3.0',
          description: 'Pinned bulk RNA-seq workflow.',
          engines: ['nextflow'],
          tags: ['bulk-rnaseq'],
        },
        schema_version: '1.0.0',
        capabilities: { supports: ['validation', 'input_authoring'] },
        upstream_identity: {
          name: 'nf-core/rnaseq',
          version: '3.26.0',
          revision: 'e7ca46272c8f9d5ceee3f71759f4ba551d3217a4',
        },
        availability: {
          authoring: 'available',
          execution: 'not_configured',
          reason_code: 'WORKFLOW_EXECUTION_NOT_CONFIGURED',
        },
      },
      issues: [],
    });

    const response =
      await createGeneratedWorkflowClient().getWorkflow('bulk-rnaseq');

    expect(getWorkflow).toHaveBeenCalledWith('bulk-rnaseq');
    expect(response.workflow?.upstream_identity).toMatchObject({
      name: 'nf-core/rnaseq',
      version: '3.26.0',
    });
    expect(response.workflow?.availability.execution).toBe('not_configured');
  });

  it('uses generated validation and schema operations', async () => {
    vi.mocked(getWorkflowSchema).mockResolvedValue({
      ok: true,
      workflow_id: 'encode',
      schema: {
        schema_version: '1.0.0',
        schema_dialect: 'https://json-schema.org/draft/2020-12/schema',
        coverage: {
          config: 'partial',
          samples: 'complete',
          options: 'complete',
        },
        authoring_modes: {
          config: ['schema_form', 'yaml'],
          samples: ['tsv_upload', 'inline_table'],
          options: ['schema_form'],
        },
        input_modes: {
          config: ['object'],
          samples: ['inline_rows', 'server_path'],
          options: ['object'],
        },
        limits: {
          max_request_bytes: 2_097_152,
          max_sample_rows: 1_000,
          max_sample_columns: 64,
          max_sample_column_name_length: 128,
          max_sample_cell_length: 4_096,
        },
        config_schema: { type: 'object' },
        sample_schema: { type: 'table' },
        option_schema: {},
      },
      issues: [],
    });
    vi.mocked(validateWorkflow).mockResolvedValue({
      ok: true,
      workflow_id: 'encode',
      value: null,
      snapshot: null,
      issues: [],
    });
    const client = createGeneratedWorkflowClient();

    const schema = await client.getWorkflowSchema('encode');
    const validation = await client.validateWorkflow('encode', {
      config: { genome: 'hg38' },
      samples: 'samples.tsv',
      options: {},
    });

    expect(schema.schema_hints?.config_schema).toEqual({ type: 'object' });
    expect(schema.schema_hints?.schema_version).toBe('1.0.0');
    expect(schema.schema_hints?.input_modes?.samples).toEqual([
      'inline_rows',
      'server_path',
    ]);
    expect(validation.ok).toBe(true);
    expect(validateWorkflow).toHaveBeenCalledWith('encode', {
      config: { genome: 'hg38' },
      samples: 'samples.tsv',
      options: {},
    });
  });

  it('keeps Project/Sample selection separate and sends it atomically', async () => {
    vi.mocked(validateWorkflow).mockResolvedValue({
      ok: true,
      workflow_id: 'encode',
      value: null,
      snapshot: null,
      issues: [],
    });
    const client = createGeneratedWorkflowClient();
    const inputs = {
      config: { genome: 'hg38' },
      samples: 'samples.tsv',
      options: {},
    };

    const selection = {
      project_id: 'prj_11111111111111111111111111111111',
      sample_revision_ids: [
        'smpr_22222222222222222222222222222222',
        'smpr_33333333333333333333333333333333',
      ],
      input_selections: [
        {
          input_use_key: 'primary_reads',
          occurrence: 0,
          input_file_revision_ids: [
            'inpfr_44444444444444444444444444444444',
          ],
        },
      ],
    } as const;

    await client.validateWorkflow('encode', inputs, selection);

    expect(inputs).toEqual({
      config: { genome: 'hg38' },
      samples: 'samples.tsv',
      options: {},
    });
    expect(selection.input_selections[0].input_file_revision_ids).toEqual([
      'inpfr_44444444444444444444444444444444',
    ]);
    expect(validateWorkflow).toHaveBeenCalledWith('encode', {
      config: { genome: 'hg38' },
      samples: 'samples.tsv',
      options: {},
      project_id: 'prj_11111111111111111111111111111111',
      sample_revision_ids: [
        'smpr_22222222222222222222222222222222',
        'smpr_33333333333333333333333333333333',
      ],
      input_selections: [
        {
          input_use_key: 'primary_reads',
          occurrence: 0,
          input_file_revision_ids: [
            'inpfr_44444444444444444444444444444444',
          ],
        },
      ],
    });
  });

  it('calls the generated preflight operation', async () => {
    vi.mocked(triggerPreflight).mockResolvedValue({
      ok: true,
      run: null,
      issues: [],
    });

    const response = await createGeneratedRunClient().preflightRun('run-1');

    expect(triggerPreflight).toHaveBeenCalledWith('run-1');
    expect(response).toEqual({ ok: true, run: null, issues: [] });
  });

  it('calls the generated start operation', async () => {
    vi.mocked(startRun).mockResolvedValue({ ok: true, run: null, issues: [] });

    const response = await createGeneratedRunClient().startRun('run-1');

    expect(startRun).toHaveBeenCalledWith('run-1');
    expect(response).toEqual({ ok: true, run: null, issues: [] });
  });

  it('preserves a verified generated reference projection on run detail', async () => {
    const referenceProfile = {
      profile_id: `refp_${'1'.repeat(32)}`,
      revision_id: `refpr_${'2'.repeat(32)}`,
      revision_number: 3,
      display_name: 'Human GRCh38',
      organism: 'Homo sapiens',
      assembly: 'GRCh38',
      identity_sha256: 'a'.repeat(64),
    };
    vi.mocked(getRun).mockResolvedValue({
      ok: true,
      run: {
        run_id: 'run-reference-1',
        workflow_id: 'encode',
        status: 'succeeded',
        created_at: '2026-08-03T00:00:00Z',
        updated_at: '2026-08-03T00:01:00Z',
        started_at: '2026-08-03T00:00:10Z',
        ended_at: '2026-08-03T00:01:00Z',
        current_stage: null,
        cancellation_reason: null,
        reference_profile: referenceProfile,
      },
      issues: [],
    });

    const response = await createGeneratedRunClient().getRun('run-reference-1');

    expect(response.run?.reference_profile).toEqual(referenceProfile);
  });

  it('allows an absent legacy reference projection but rejects malformed data', async () => {
    const legacyRun = {
      run_id: 'run-legacy-1',
      workflow_id: 'encode',
      status: 'succeeded',
      created_at: '2026-08-03T00:00:00Z',
      updated_at: '2026-08-03T00:01:00Z',
      started_at: null,
      ended_at: null,
      current_stage: null,
      cancellation_reason: null,
    };
    vi.mocked(getRun).mockResolvedValue({
      ok: true,
      run: legacyRun,
      issues: [],
    });

    const legacy = await createGeneratedRunClient().getRun('run-legacy-1');

    expect(legacy.run).not.toHaveProperty('reference_profile');

    vi.mocked(getRun).mockResolvedValue({
      ok: true,
      run: {
        ...legacyRun,
        reference_profile: {
          profile_id: 'refp_not-an-opaque-id',
          revision_id: `refpr_${'2'.repeat(32)}`,
          revision_number: 1,
          display_name: 'Human GRCh38',
          organism: 'Homo sapiens',
          assembly: 'GRCh38',
          identity_sha256: 'a'.repeat(64),
        },
      },
      issues: [],
    } as never);

    await expect(
      createGeneratedRunClient().getRun('run-legacy-1'),
    ).rejects.toThrow('Run reference profile projection is invalid.');
  });

  it('converts safe ApiError details into a run issue envelope', async () => {
    vi.mocked(getRun).mockRejectedValue(
      new ApiError(404, 'RUN_NOT_FOUND', 'Run was not found.', [
        {
          code: 'RUN_NOT_FOUND',
          message: 'Run was not found.',
          severity: 'error',
          path: 'run_id',
          source: 'repository',
          hint: 'Refresh the run list.',
        },
      ]),
    );

    const response = await createGeneratedRunClient().getRun('missing');

    expect(response.ok).toBe(false);
    expect(response.issues[0]).toMatchObject({
      code: 'RUN_NOT_FOUND',
      message: 'Run was not found.',
      path: 'run_id',
      source: 'repository',
      hint: 'Refresh the run list.',
      technical_message: null,
      context: {},
    });
  });

  it('normalizes optional agent response collections', async () => {
    vi.mocked(chatWithWorkflowAgent).mockResolvedValue({
      ok: true,
      message: 'Ready.',
    } as Awaited<ReturnType<typeof chatWithWorkflowAgent>>);

    const response = await createGeneratedAgentClient().chat('encode', {
      session_id: null,
      message: 'Explain this.',
      context: null,
    });

    expect(response).toEqual({
      ok: true,
      session_id: null,
      message: 'Ready.',
      suggestions: [],
      tool_calls: [],
      issues: [],
    });
  });
});
