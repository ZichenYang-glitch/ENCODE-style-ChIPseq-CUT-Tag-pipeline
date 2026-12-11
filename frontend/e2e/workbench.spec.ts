import { test, expect, type Page } from '@playwright/test';
import { createHash } from 'node:crypto';

const canonical = '{ "schema_version": "bundle-v1", "items": [] }\n';
const canonicalSha = createHash('sha256').update(canonical).digest('hex');
const environment = {
  container_ready: 34, container_total: 34, isolation_level: 'cgroup_v2', cleanup_scope: 'local_controller',
  reference_ready: true, intake_root_count: 1, issues: [],
};
const workflow = {
  workflow_id: 'pack-1', name: 'Sample Count', version: '1.0.0', upstream: 'G1 PoC', engine: 'local',
  tier: 1, ready: true, offline_ready: true, reference_ready: true, hooks: ['validate', 'plan', 'extract', 'qc'],
  draft: { sample_count: 96, updated_at: '2026-12-11T00:00:00Z' }, readiness_reasons: [],
};
const schema = {
  schema_version: '1.0.0', schema_dialect: 'https://json-schema.org/draft/2020-12/schema', contract_sha256: 'a'.repeat(64),
  coverage: { config: 'complete', samples: 'complete', options: 'complete' },
  authoring_modes: { config: ['schema_form', 'yaml'], samples: ['tsv_upload', 'inline_table'], options: ['schema_form'] },
  input_modes: { config: ['object'], samples: ['inline_rows'], options: ['object'] },
  limits: { max_request_bytes: 2_097_152, max_sample_rows: 2_000, max_sample_columns: 64, max_sample_column_name_length: 128, max_sample_cell_length: 4_096 },
  config_schema: {
    $schema: 'https://json-schema.org/draft/2020-12/schema', type: 'object', title: 'Run configuration',
    properties: { threads: { type: 'integer', title: 'Threads', default: 8, minimum: 1 } }, additionalProperties: false,
  },
  option_schema: { $schema: 'https://json-schema.org/draft/2020-12/schema', type: 'object', properties: { strict_inputs: { type: 'boolean', default: false } }, additionalProperties: false },
  sample_schema: {
    $schema: 'https://json-schema.org/draft/2020-12/schema', type: 'array', minItems: 1, maxItems: 2_000,
    items: { type: 'object', required: ['sample', 'fastq_1', 'layout'], additionalProperties: false, properties: {
      sample: { type: 'string', minLength: 1 }, fastq_1: { type: 'string', minLength: 1 },
      layout: { type: 'string', enum: ['SE', 'PE'] }, fastq_2: { type: 'string' },
    } },
  },
};
const rows = Array.from({ length: 96 }, (_, index) => ({
  row_id: `row-${index}`,
  cells: { sample: index === 40 ? '001' : `S${String(index).padStart(2, '0')}`, fastq_1: `opaque-ref-${index}`, layout: 'SE', fastq_2: '' },
}));
const run = {
  run_id: 'run-1', workflow_id: 'pack-1', revision: 3, state: 'failed', active_attempt_id: 'attempt-2',
  parent_attempt_id: 'attempt-1', resume_eligible: true, resume_reasons: [], cache_envelope_sha256: 'cache-sha',
  isolation_level: 'cgroup_v2', cleanup_scope: 'local_controller', created_at: '2026-12-11T00:00:00Z', updated_at: '2026-12-11T00:00:00Z',
};
const failedTask = {
  task_key: 'task-failed', attempt_id: 'attempt-2', process: 'FQC', execution: 'FAILED', sample_id: null,
  sample_attribution: 'UNASSIGNED', task_hash: 'task-hash', native_id: '17', exit_status: 137,
  started_at: null, completed_at: null, duration_seconds: null, log_artifact_id: 'log-1', filtered_upstream: false,
};

async function mockControlPlane(page: Page, agent = false) {
  let draft = {
    schema_version: 'intake-draft-workbench-v1', draft_id: 'draft-1', workflow_id: 'pack-1', pack_id: 'pack-1',
    revision: 0, contract_sha256: 'a'.repeat(64), updated_at: '2026-12-11T00:00:00Z',
    config: { threads: 8 }, options: { strict_inputs: false }, yaml_text: 'threads: 8\n',
    reference_profile_revision_id: null, sample_rows: rows, intake: {}, pairing_confirmation: null,
  };
  const state = { putCount: 0, createCount: 0, startCount: 0, agentCount: 0, validationModes: [] as string[], putBodies: [] as unknown[], agentContexts: [] as unknown[] };
  await page.route('**/api/v1/**', async (route) => {
    const request = route.request();
    const url = new URL(request.url());
    const path = url.pathname;
    const method = request.method();
    const json = (body: unknown, status = 200) => route.fulfill({ status, contentType: 'application/json', body: JSON.stringify(body) });
    if (path === '/api/v1/auth/session') return json({ ok: true, setup_required: false, authenticated: true, principal: { user_id: 'user-1', username: 'scientist', role: 'member' } });
    if (path === '/api/v1/viewer-config') return json({ viewer_url: '/viewer.html', agent_slots: agent ? [{ slot_id: 'local', display_name: 'Offline Agent', protocol: 'ag-ui-v1', transport: 'same_origin_relay', endpoint_url: '/api/v1/agent-slots/local/runs', capabilities: { intake_patch: true, evidence_explain: true, handoff_guide: true } }] : [] });
    if (path === '/api/v1/workflows/') return json({ workflows: [workflow], environment });
    if (path === '/api/v1/workflows/pack-1') return json({ workflow, environment, description: 'Deterministic sample counting Pack.' });
    if (path === '/api/v1/workflows/pack-1/schema') return json(schema);
    if (path === '/api/v1/workflows/pack-1/intake-draft' && method === 'GET') return json(draft);
    if (path === '/api/v1/workflows/pack-1/intake-draft' && method === 'PUT') {
      state.putCount += 1;
      const body = request.postDataJSON();
      state.putBodies.push(body);
      if (body.schema_version === 'intake-patch-v1') {
        const nextRows = draft.sample_rows.map((row) => {
          const cellCmd = body.commands.find((cmd: { type: string; row_id?: string; column?: string; value?: string }) => cmd.type === 'set_cell' && cmd.row_id === row.row_id);
          return cellCmd ? { ...row, cells: { ...row.cells, [cellCmd.column]: cellCmd.value } } : row;
        });
        draft = { ...draft, sample_rows: nextRows, revision: draft.revision + 1, updated_at: '2026-12-11T00:01:00Z' };
      } else {
        draft = {
          ...draft,
          config: body.config,
          options: body.options,
          sample_rows: body.sample_rows,
          yaml_text: body.yaml_text ?? draft.yaml_text,
          reference_profile_revision_id: body.reference_profile_revision_id ?? draft.reference_profile_revision_id,
          revision: draft.revision + 1,
          updated_at: '2026-12-11T00:01:00Z',
        };
      }
      return json(draft);
    }
    if (path === '/api/v1/workflows/pack-1/validate') {
      const body = request.postDataJSON();
      state.validationModes.push(body.mode);
      return json({ valid: true, issues: [], snapshot_id: body.mode === 'issue_snapshot' ? 'snapshot-1' : null, snapshot_sha256: body.mode === 'issue_snapshot' ? 'b'.repeat(64) : null });
    }
    if (path === '/api/v1/workflows/pack-1/runs' && method === 'POST') { state.createCount += 1; return json({ run }); }
    if (path === '/api/v1/intake-scans' && method === 'GET') return json({ roots: [{ root_id: 'root-1', display_name: 'Controlled FASTQ root' }] });
    if (path === '/api/v1/intake-scans' && method === 'POST') return json({ scan_id: 'scan-1', files: [], next_cursor: null, pairing_proposal: null });
    if (path === '/api/v1/runs' && method === 'GET') return json({ runs: [run], next_cursor: null });
    if (path === '/api/v1/runs/run-1' && method === 'GET') return json({ run });
    if (path === '/api/v1/runs/run-1/start') { state.startCount += 1; return json({ run }); }
    if (path === '/api/v1/runs/run-1/task-evidence') return json({ run_id: 'run-1', attempt_id: url.searchParams.get('attempt_id') ?? 'attempt-2', items: [failedTask], next_cursor: null, complete: true, issues: [] });
    if (path === '/api/v1/runs/run-1/logs') return json({ chunks: [{ cursor: '1', text: 'process exited 137\n' }], next_cursor: null, complete: true });
    if (path === '/api/v1/runs/run-1/generations') return json({ run_id: 'run-1', current_generation_id: 'gen-current', generations: [
      { generation_id: 'gen-current', attempt_id: 'attempt-2', manifest_sha256: 'c'.repeat(64), current: true, state: 'retained', retention_policy: 'standard' },
      { generation_id: 'gen-old', attempt_id: 'attempt-1', manifest_sha256: 'd'.repeat(64), current: false, state: 'deleted', retention_policy: 'ephemeral' },
    ] });
    if (path === '/api/v1/runs/run-1/generations/gen-old/handoff') return json({ ok: false, issues: [{ code: 'GENERATION_RECLAIMED', message: 'Generation reclaimed.', severity: 'error', path: null, source: null, hint: null }] }, 410);
    if (path === '/api/v1/runs/run-1/generations/gen-current/handoff') return json({ run_id: 'run-1', attempt_id: 'attempt-2', generation_id: 'gen-current', manifest_sha256: 'c'.repeat(64), bundle_json: canonical, bundle_json_sha256: canonicalSha, consumers: [{ consumer_id: 'inspector', display_name: 'Standard Bundle Inspector', argv: ['bundle', 'verify', '<generation-dir>'] }], issues: [] });
    if (path === '/api/v1/runs/run-1/artifacts') return json({ generation_id: url.searchParams.get('generation_id'), artifacts: [], next_cursor: null });
    if (path === '/api/v1/runs/run-1/qc-metrics') return json({ generation_id: url.searchParams.get('generation_id'), metrics: [{ sample_id: 'S00', membership: 'unknown', metric: 'mapping', value: null, reason_code: 'missing' }], matrix_columns: ['S00'], ready_handoff: false });
    if (path === '/api/v1/runs/run-1/browser-session') return json({ run_id: 'run-1', generation_id: url.searchParams.get('generation_id'), session_id: 'pin-1', tracks: [{ artifact_id: 'track-1', generation_id: url.searchParams.get('generation_id'), name: 'Coverage', format: 'bigWig', status: 'ready', reason_code: null, data_size: 4096, index_size: null }] });
    if (path === '/api/v1/agent-slots/local/runs' && method === 'POST') {
      state.agentCount += 1;
      state.agentContexts.push(request.postDataJSON()?.context ?? []);
      const patch = { schema_version: 'intake-patch-v1', proposal_id: 'proposal-1', agent_id: 'offline-agent', draft_id: 'draft-1', base_revision: draft.revision, contract_sha256: 'a'.repeat(64), commands: [{ type: 'set_cell', row_id: 'row-40', column: 'sample', value: '002' }] };
      const frames = [
        { type: 'RUN_STARTED' },
        { type: 'CUSTOM', name: 'helixweave.intake_patch', value: patch },
        { type: 'RUN_FINISHED' },
      ].map((event) => `data: ${JSON.stringify(event)}\n\n`).join('');
      return route.fulfill({ status: 200, headers: { 'content-type': 'text/event-stream' }, body: frames });
    }
    return json({ ok: false, issues: [{ code: 'UNEXPECTED_E2E_REQUEST', message: `${method} ${path}`, severity: 'error', path: null, source: null, hint: null }] }, 404);
  });
  return state;
}

test('@packs catalog exposes readiness and both themes without legacy navigation', async ({ page }) => {
  await mockControlPlane(page);
  await page.goto('/workflows');
  await expect(page.getByTestId('pack-catalog')).toBeVisible();
  await expect(page.getByText('Environment Ready')).toBeVisible();
  await expect(page.getByRole('heading', { name: 'Sample Count' })).toBeVisible();
  await expect(page.getByRole('link', { name: 'Catalog', exact: true })).toHaveCount(0);
  await page.getByRole('button', { name: 'Switch to Dark Room' }).click();
  await expect(page.locator('html')).toHaveAttribute('data-theme', 'dark-room');
  await page.getByRole('button', { name: 'Switch to Lab Day' }).click();
  await expect(page.locator('html')).toHaveAttribute('data-theme', 'lab-day');
});

test('@author loads 96 stable samples and sends explicit validation modes', async ({ page }) => {
  const state = await mockControlPlane(page);
  await page.goto('/workflows/pack-1/new-run');
  await expect(page.getByTestId('author-workbench')).toBeVisible();
  await page.getByRole('button', { name: /Samples/ }).click();
  await expect(page.getByText('Sample Sheet · 96 rows')).toBeVisible();
  await expect(page.getByLabel('Sample 001 Sample')).toHaveValue('001');
  await expect(page.getByLabel('Sample 001 fastq_2')).toHaveAttribute('placeholder', '<"">');
  await page.getByRole('button', { name: /Review/ }).click();
  await page.getByRole('button', { name: 'Shadow Validate' }).click();
  await expect(page.getByText('Scientific Validation Passed')).toBeVisible();
  await page.getByRole('button', { name: 'Issue Snapshot' }).click();
  await expect(page.getByRole('button', { name: 'Create Run (does not start)' })).toBeEnabled();
  expect(state.validationModes).toEqual(['shadow', 'issue_snapshot']);
  expect(state.createCount).toBe(0);
  expect(state.startCount).toBe(0);
});

test('@evidence preserves FAILED + UNASSIGNED and reaches logs in two clicks', async ({ page }) => {
  await mockControlPlane(page);
  await page.goto('/runs/run-1?view=evidence');
  await page.getByRole('button', { name: 'UNASSIGNED FQC FAILED' }).click();
  await expect(page.getByText('UNASSIGNED · null (not guessed)')).toBeVisible();
  await expect(page.getByText('137')).toBeVisible();
  await page.getByRole('button', { name: '.command.err · Open Full Log' }).click();
  await expect(page.getByLabel('Full task log')).toContainText('process exited 137');
});

test('@handoff verifies canonical bytes and retains a 410 historical tombstone', async ({ page }) => {
  await mockControlPlane(page);
  await page.goto('/runs/run-1?view=handoff');
  await expect(page.getByText('SHA-256 Verified')).toBeVisible();
  await expect(page.getByText('unknown > 0 · Ready handoff is blocked regardless of presentation.')).toBeVisible();
  await page.getByLabel('Generation pin · never auto-fallback').selectOption('gen-old');
  await expect(page.getByText('Tombstone for gen-old')).toBeVisible();
  await expect(page.getByText('410 GONE — Generation Reclaimed')).toBeVisible();
  await expect(page.getByText('Tombstone for gen-old')).toBeVisible();
});

test('@agent-dock is lazy and a legal patch causes exactly one CAS PUT and no run action', async ({ page }) => {
  const state = await mockControlPlane(page, true);
  const agentModuleRequests: string[] = [];
  page.on('request', (request) => { if (request.url().includes('AgentDock')) agentModuleRequests.push(request.url()); });
  await page.goto('/workflows/pack-1/new-run');
  await expect(page.getByTestId('author-workbench')).toBeVisible();
  expect(agentModuleRequests).toHaveLength(0);
  expect(state.agentCount).toBe(0);
  await page.getByRole('button', { name: 'Agent', exact: true }).click();
  await expect(page.getByRole('dialog', { name: 'AgentDock' })).toBeVisible();
  expect(state.agentCount).toBe(0);
  await page.getByLabel('Request').fill('Propose a stable sample ID correction.');
  await page.getByRole('button', { name: 'Send metadata-only request' }).click();
  await expect(page.getByLabel('Draft Patch Card')).toBeVisible();
  await expect(page.getByRole('button', { name: 'Apply whole patch via CAS' })).toBeEnabled();
  await page.getByRole('button', { name: 'Apply whole patch via CAS' }).click();
  await expect(page.getByText('One conditional draft PUT completed. Any old snapshot is stale; no run action was started.')).toBeVisible();
  await expect.poll(() => state.putCount).toBe(1);
  expect(state.putBodies[0]).toMatchObject({ schema_version: 'intake-patch-v1', proposal_id: 'proposal-1' });
  expect(state.agentContexts[0]).toEqual([expect.objectContaining({ description: 'draft' })]);
  expect(state.createCount).toBe(0);
  expect(state.startCount).toBe(0);
});

test('a subsequent manual edit survives an in-flight approved draft update', async ({ page }) => {
  const state = await mockControlPlane(page, true);
  let release!: () => void;
  const responseGate = new Promise<void>((resolve) => { release = resolve; });
  let accepted!: () => void;
  const requestStarted = new Promise<void>((resolve) => { accepted = resolve; });
  await page.route('**/api/v1/workflows/pack-1/intake-draft', async (route) => {
    if (route.request().method() === 'PUT' && route.request().postDataJSON().schema_version === 'intake-patch-v1') {
      accepted();
      await responseGate;
    }
    await route.fallback();
  });
  await page.goto('/workflows/pack-1/new-run');
  const threads = page.getByRole('spinbutton').first();
  await expect(threads).toHaveValue('8');
  await page.getByRole('button', { name: 'Agent', exact: true }).click();
  await page.getByLabel('Request', { exact: true }).fill('Correct the selected sample label.');
  await page.getByRole('button', { name: 'Send metadata-only request' }).click();
  await page.getByRole('button', { name: 'Apply whole patch via CAS' }).click();
  await requestStarted;
  await threads.fill('16');
  await expect(threads).toHaveValue('16');
  release();
  await expect(page.getByText(/One conditional draft PUT completed/)).toBeVisible();
  await expect(threads).toHaveValue('16', { timeout: 2000 });
  await expect.poll(() => state.putCount).toBe(2);
});

test('the failed task on the final evidence page is discoverable', async ({ page }) => {
  await mockControlPlane(page);
  await page.route('**/api/v1/runs/run-1', (route) => route.fulfill({ json: {
    run: { ...run, state: 'running', parent_attempt_id: null, resume_eligible: false },
  } }));
  await page.route('**/api/v1/runs/run-1/task-evidence*', async (route) => {
    const params = new URL(route.request().url()).searchParams;
    const start = Number(params.get('cursor') ?? 0);
    const pageSize = Number(params.get('limit') ?? 100);
    const all = Array.from({ length: 501 }, (_, i) => ({
      ...failedTask, process: 'Count', task_key: 'task-' + (i + 1), sample_id: 'S' + (i + 1),
      execution: i === 500 ? 'FAILED' : 'SUCCEEDED', exit_status: i === 500 ? 137 : 0, sample_attribution: 'TAG',
    }));
    const matches = params.get('execution') ? all.filter((row) => row.execution === params.get('execution')) : all;
    const next = start + pageSize < matches.length ? String(start + pageSize) : null;
    await route.fulfill({ json: { run_id: 'run-1', attempt_id: 'attempt-2', items: matches.slice(start, start + pageSize), next_cursor: next, complete: next === null, issues: [] } });
  });
  await page.goto('/runs/run-1?view=evidence');
  await expect(page.getByRole('button', { name: 'S1 Count SUCCEEDED' })).toBeVisible();
  await page.getByRole('button', { name: 'FAILED', exact: true }).click();
  const next = page.getByRole('button', { name: /next|load more/i });
  for (let pageIndex = 0; pageIndex < 6 && await next.isVisible() && await next.isEnabled(); pageIndex++) await next.click();
  await expect(page.getByRole('button', { name: 'S501 Count FAILED' })).toBeVisible({ timeout: 1500 });
});

test('an open handoff page observes reclamation after explicit deletion', async ({ page }) => {
  await mockControlPlane(page);
  await page.route('**/api/v1/runs/run-1', (route) => route.fulfill({ json: {
    run: { ...run, state: 'succeeded', active_attempt_id: null, parent_attempt_id: 'attempt-2', resume_eligible: false },
  } }));
  let deleted = false;
  let readsAfter = 0;
  await page.route('**/api/v1/runs/run-1/generations', async (route) => {
    if (route.request().method() === 'DELETE') {
      deleted = true;
      return route.fulfill({ status: 202, json: { ok: true, operation_id: 'local-fixture-operation' } });
    }
    if (deleted) return route.fulfill({ json: { run_id: 'run-1', current_generation_id: 'gen-current', generations: [
      { generation_id: 'gen-current', attempt_id: 'attempt-2', manifest_sha256: 'c'.repeat(64), current: true, state: 'deleted', retention_policy: 'standard' },
    ] } });
    return route.fallback();
  });
  await page.route('**/api/v1/runs/run-1/generations/gen-current/handoff', (route) => {
    if (!deleted) return route.fallback();
    readsAfter++;
    return route.fulfill({ status: 410, json: { ok: false, issues: [{ code: 'GENERATION_RECLAIMED', message: 'Generation reclaimed.' }] } });
  });
  await page.goto('/runs/run-1?view=handoff');
  await expect(page.getByText('SHA-256 Verified')).toBeVisible();
  await page.getByRole('button', { name: 'Explicit delete…' }).click();
  await page.getByLabel('Type exact generation ID to authorize').fill('gen-current');
  await page.getByRole('button', { name: 'Authorize exact delete' }).click();
  await expect(page.getByLabel('Generation pin · never auto-fallback').locator('option:checked')).toContainText('deleted');
  await expect(page.getByText('Tombstone for gen-current')).toBeVisible({ timeout: 1500 });
  await expect(page.getByText('SHA-256 Verified')).toHaveCount(0);
  expect(readsAfter).toBeGreaterThanOrEqual(1);
});

test('a draft conflict freezes snapshot submission until the server draft is reloaded', async ({ page }) => {
  await mockControlPlane(page);
  await page.route('**/api/v1/workflows/pack-1/intake-draft', (route) => {
    if (route.request().method() !== 'PUT') return route.fallback();
    return route.fulfill({ status: 409, json: { ok: false, issues: [{ code: 'REVISION_CONFLICT', message: 'A newer draft was saved.' }] } });
  });
  await page.goto('/workflows/pack-1/new-run');
  await page.getByRole('spinbutton').first().fill('16');
  await expect(page.getByText(/409 REVISION\/CONTRACT CONFLICT/)).toBeVisible();
  await page.getByRole('button', { name: /Review/ }).click();
  await expect(page.getByRole('button', { name: 'Issue Snapshot' })).toBeDisabled({ timeout: 1500 });
});
