import { test, expect, type Page } from '@playwright/test';
import { readResultZip } from './readResultZip';
import { createHash } from 'node:crypto';
import { readFile } from 'node:fs/promises';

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

async function mockControlPlane(page: Page, agent = false, options: {
  interrupt?: boolean; waitForAgent?: Promise<void>; invalidLayout?: boolean; emptyConfig?: boolean; sampleRows?: typeof rows;
} = {}) {
  let draft = {
    schema_version: 'intake-draft-workbench-v1', draft_id: 'draft-1', workflow_id: 'pack-1', pack_id: 'pack-1',
    revision: 0, contract_sha256: 'a'.repeat(64), updated_at: '2026-12-11T00:00:00Z',
    config: options.emptyConfig ? {} : { threads: 8 }, options: { strict_inputs: false },
    yaml_text: options.emptyConfig ? '{}\n' : 'threads: 8\n',
    reference_profile_revision_id: null, sample_rows: options.sampleRows ?? rows, intake: {}, pairing_confirmation: null,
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
      if (options.invalidLayout) patch.commands.push({ type: 'set_cell', row_id: 'row-41', column: 'layout', value: 'unknown' });
      const frames = [
        { type: 'RUN_STARTED' },
        { type: 'CUSTOM', name: 'helixweave.intake_patch', value: patch },
        ...(options.interrupt ? [] : [{ type: 'RUN_FINISHED' }]),
      ].map((event) => `data: ${JSON.stringify(event)}\n\n`).join('');
      await options.waitForAgent;
      return route.fulfill({ status: 200, headers: { 'content-type': 'text/event-stream' }, body: frames });
    }
    return json({ ok: false, issues: [{ code: 'UNEXPECTED_E2E_REQUEST', message: `${method} ${path}`, severity: 'error', path: null, source: null, hint: null }] }, 404);
  });
  return state;
}

test('@system signing out hides the admin list and a member never reloads it', async ({ page }) => {
  await mockControlPlane(page);
  let principal: { user_id: string; username: string; role: string } | null =
    { user_id: 'a1', username: 'lab-admin', role: 'admin' };
  const requestingRoles = new Set<string | undefined>();
  await page.route('**/api/v1/auth/accounts**', route => {
    requestingRoles.add(principal?.role);
    return route.fulfill({ json: { accounts: [principal] } });
  });
  await page.route('**/api/v1/auth/logout', route => {
    principal = null;
    return route.fulfill({ json: { ok: true } });
  });
  await page.route('**/api/v1/auth/login', route => {
    principal = { user_id: 'm1', username: 'scientist', role: 'member' };
    return route.fulfill({ json: { ok: true, principal } });
  });
  await page.route('**/api/v1/auth/session', route => route.fulfill({
    json: { ok: true, authenticated: !!principal, setup_required: false, principal },
  }));
  await page.goto('/system');
  const panel = page.getByRole('region', { name: 'Members' });
  await expect(panel.getByText('lab-admin')).toBeVisible();
  await page.getByRole('button', { name: 'Sign out' }).click();
  await expect(panel).toHaveCount(0);
  await page.getByLabel('Username').fill('scientist');
  await page.getByLabel('Password').fill('synthetic-login');
  await page.getByRole('button', { name: 'Sign in' }).click();
  await expect(page.getByText('scientist · member')).toBeVisible();
  await expect(panel).toHaveCount(0);
  expect([...requestingRoles]).toEqual(['admin']);
});

test('@system admins manage members with scoped actions and confirmations', async ({ page, context, baseURL }) => {
  await mockControlPlane(page);
  const principal = { user_id: 'a1', username: 'lab-admin', role: 'admin' };
  const accounts = [
    principal,
    { user_id: 'a2', username: 'peer', role: 'admin' },
    { user_id: 'a3', username: 'former', role: 'admin', disabled: true },
  ];
  const member = { user_id: 'm1', username: 'new-member', role: 'member', disabled: false };
  const writes: unknown[] = [];
  await context.addCookies([{ name: 'helixweave_csrf', value: 'test-csrf', url: baseURL }]);
  await page.route('**/api/v1/auth/session', route => route.fulfill({
    json: { ok: true, authenticated: true, setup_required: false, principal },
  }));
  await page.route('**/api/v1/auth/accounts**', route => {
    const request = route.request();
    if (request.method() === 'GET') return route.fulfill({ json: { accounts } });
    const path = new URL(request.url()).pathname;
    const body = request.postDataJSON();
    writes.push([request.method(), path, body, request.headers()['x-csrf-token']]);
    if (path.endsWith('/accounts')) {
      accounts.push(member);
      return route.fulfill({ json: { accounts } });
    }
    if (path.endsWith('/status')) member.disabled = body.disabled;
    return route.fulfill({ json: { ok: true } });
  });
  await page.goto('/system');
  const panel = page.getByRole('region', { name: 'Members' });
  await expect(panel.getByRole('listitem')).toHaveCount(3);
  await expect(panel.getByRole('listitem').getByRole('button')).toHaveCount(0);
  await panel.getByRole('button', { name: 'Create member' }).click();
  const dialog = page.getByRole('dialog');
  await dialog.getByLabel('Username').fill(member.username);
  await dialog.getByLabel('New password').fill('synthetic-first');
  await dialog.getByRole('button', { name: 'Create member' }).click();
  const actions = panel.getByRole('group', { name: 'Actions for new-member' });
  await expect(actions).toBeVisible();
  await page.setViewportSize({ width: 390, height: 844 });
  await page.getByRole('button', { name: 'Switch to Dark Room' }).click();
  expect(await page.evaluate(() => document.documentElement.scrollWidth)).toBeLessThanOrEqual(390);

  await actions.getByRole('button', { name: 'Disable' }).click();
  await dialog.getByRole('button', { name: 'Cancel' }).click();
  expect(writes).toHaveLength(1);
  for (const name of ['Disable', 'Enable', 'Reset password', 'Revoke sessions']) {
    await actions.getByRole('button', { name }).click();
    await expect(dialog.getByRole('heading')).toContainText(member.username);
    if (name === 'Reset password') await dialog.getByLabel('New password').fill('synthetic-next');
    await dialog.getByRole('button', { name }).click();
    await expect(dialog).toHaveCount(0);
  }
  const root = '/api/v1/auth/accounts';
  expect(writes).toEqual([
    ['POST', root, { username: member.username, password: 'synthetic-first' }, 'test-csrf'],
    ['POST', root + '/m1/status', { disabled: true }, 'test-csrf'],
    ['POST', root + '/m1/status', { disabled: false }, 'test-csrf'],
    ['POST', root + '/m1/password', { password: 'synthetic-next' }, 'test-csrf'],
    ['POST', root + '/m1/sessions/revoke', null, 'test-csrf'],
  ]);
});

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
  await expect(page.getByRole('button', { name: 'Agent', exact: true })).toHaveCount(0);
  await page.getByRole('button', { name: 'Search workspace' }).click();
  const search = page.getByRole('textbox', { name: 'Search destinations' });
  await search.fill('pack-1');
  await search.press('Enter');
  await expect(page).toHaveURL(/workflows\/pack-1$/);
  await page.getByRole('link', { name: 'Resume Draft' }).click();
  await expect(page.getByTestId('author-workbench')).toBeVisible();
  await page.setViewportSize({ width: 390, height: 844 });
  await page.getByRole('navigation', { name: 'Workspace' }).getByRole('link', { name: 'Runs' }).click();
  await expect(page.getByRole('listitem').getByRole('link', { name: /Run details/ })).toBeInViewport();
  expect(await page.evaluate(() => document.documentElement.scrollWidth)).toBeLessThanOrEqual(390);
});

test('@packs a catalog preview shows declared outputs without fetching a draft or writing', async ({ page }) => {
  await mockControlPlane(page);
  const preview = { ...workflow, workflow_id: 'count-preview', name: 'Count preview', draft: null,
    ready: false, offline_ready: false, reference_ready: false, readiness_reasons: ['PACK_READ_ONLY'],
    engine: 'nextflow', review_only: false, qc_metric_count: 0, declared_roles: ['sample_count', 'total'] };
  await page.route('**/api/v1/workflows/', route => route.fulfill({ json: { workflows: [workflow, preview], environment } }));
  await page.route('**/api/v1/workflows/count-preview', route => route.fulfill({ json: { workflow: preview, environment } }));
  const writesOrDrafts: string[] = [];
  page.on('request', request => {
    const path = new URL(request.url()).pathname;
    if (path.startsWith('/api/') && (request.method() !== 'GET' || path.endsWith('/intake-draft'))) writesOrDrafts.push(path);
  });
  await page.setViewportSize({ width: 390, height: 844 });
  await page.goto('/workflows');
  const row = page.getByRole('article').filter({ hasText: 'Count preview' });
  await row.getByText(/Administrator preview/).click();
  await expect(row.getByText('helixweave pack install PACK --config SITE')).toBeVisible();
  await row.getByText('Details and outputs').click();
  await expect(row.getByText('sample_count, total')).toBeVisible();
  expect(await page.evaluate(() => document.documentElement.scrollWidth)).toBeLessThanOrEqual(390);
  await row.getByRole('link', { name: 'Inspect Pack' }).click();
  await expect(page.getByText('Parameters and sample columns')).toBeVisible();
  await expect(page.getByText('sample_count, total')).toBeVisible();
  await expect(page.getByText('No structured QC metrics declared')).toBeVisible();
  await page.getByText(/Administrator preview/).click();
  await expect(page.getByText(/Only a site administrator can approve/)).toBeVisible();
  await expect(page.getByRole('link', { name: /New Run|Resume Draft/ })).toHaveCount(0);
  expect(await page.evaluate(() => document.documentElement.scrollWidth)).toBeLessThanOrEqual(390);
  expect(writesOrDrafts).toEqual([]);
});

test('@author loads 96 stable samples and sends explicit validation modes', async ({ page }) => {
  const state = await mockControlPlane(page);
  await page.goto('/workflows/pack-1/new-run');
  await expect(page.getByTestId('author-workbench')).toBeVisible();
  await expect(page.getByRole('button', { name: 'Inputs', exact: true })).toBeVisible();
  await expect(page.getByText('96 distinct samples · 96 records')).toBeVisible();
  await expect(page.getByLabel('Sample 001 Sample')).toHaveValue('001');
  await expect(page.getByLabel('Sample 001 fastq_2')).toHaveAttribute('placeholder', '<"">');
  await page.setViewportSize({ width: 390, height: 844 });
  const sheet = page.getByLabel('Virtual sample sheet');
  const action = sheet.getByRole('button', { name: 'Remove record 41', exact: true });
  await expect(action).toBeInViewport({ ratio: 1 });
  await sheet.evaluate(el => { el.scrollLeft = el.scrollWidth; });
  expect(await sheet.evaluate(el => el.scrollLeft)).toBeGreaterThan(0);
  await expect(action).toBeInViewport({ ratio: 1 });
  await expect(page.getByLabel('Sample 001 fastq_2')).toBeInViewport({ ratio: 1 });
  await page.setViewportSize({ width: 1440, height: 900 });
  await page.getByRole('button', { name: /Review/ }).click();
  await page.getByText('Check without saving a copy').click();
  await page.getByRole('button', { name: 'Check only' }).click();
  await expect(page.getByText('Check passed · No copy saved')).toBeVisible();
  await expect(page.getByText('Checked input details')).toHaveCount(0);
  expect(state.validationModes).toEqual(['shadow']);
  expect(state.createCount).toBe(0);
  expect(state.startCount).toBe(0);
  await page.getByRole('button', { name: 'Prepare run' }).click();
  await expect(page).toHaveURL(/\/runs\/run-1\?view=evidence$/);
  expect(state.validationModes).toEqual(['shadow', 'issue_snapshot']);
  expect(state.createCount).toBe(1);
  expect(state.startCount).toBe(0);
});

test('@author prepares once and waits for an explicit start at the checked revision', async ({ page }) => {
  const state = await mockControlPlane(page);
  const button = (name: string) => page.getByRole('button', { name, exact: true });
  const created = { ...run, state: 'created', revision: 1, active_attempt_id: null, parent_attempt_id: null, resume_eligible: false };
  let current = created;
  const writes: unknown[] = [];
  let release!: () => void;
  const checking = new Promise<void>(resolve => { release = resolve; });
  await page.route('**/workflows/pack-1/runs', route => {
    writes.push(route.request().postDataJSON());
    return route.fulfill({ json: { run: created } });
  });
  await page.route('**/runs/run-1', route => route.fulfill({ json: { run: current, attempts: [] } }));
  await page.route('**/runs/run-1/preflight', async route => {
    writes.push(route.request().postDataJSON());
    await checking;
    current = { ...created, state: 'planned', revision: 3 };
    return route.fulfill({ json: { run: current } });
  });
  await page.route('**/runs/run-1/start', route => {
    writes.push(route.request().postDataJSON());
    current = { ...created, state: 'queued', revision: 4 };
    return route.fulfill({ json: { run: current } });
  });

  await page.goto('/workflows/pack-1/new-run');
  await button('Review').click();
  await expect(button('Prepare run')).toBeInViewport({ ratio: 1 });
  await page.setViewportSize({ width: 390, height: 844 });
  await expect(button('Prepare run')).toBeInViewport({ ratio: 1 });
  await expect(button('Check inputs')).toHaveCount(0);
  expect(state.validationModes).toEqual([]);
  expect(writes).toEqual([]);
  await button('Prepare run').click();
  await expect(page.getByLabel('Run status')).toContainText('Checking readiness');
  await expect(button('Check readiness')).toHaveCount(0);
  await expect(button('Start run')).toHaveCount(0);
  release();
  await expect(button('Start run')).toBeEnabled();
  await expect(page.getByLabel('Run status')).toContainText('Ready to start');
  await expect(page.getByLabel('Run status')).toContainText('Computation won’t begin until you select Start run.');
  expect(state.validationModes).toEqual(['issue_snapshot']);
  expect(writes).toEqual([
    { snapshot_id: 'snapshot-1', snapshot_sha256: 'b'.repeat(64), create_key: expect.any(String) },
    { expected_run_revision: 1 },
  ]);
  await page.reload();
  await expect(button('Start run')).toBeEnabled();
  expect(writes).toHaveLength(2);
  await button('Start run').press('Enter');
  await expect(page.getByText('Run queued', { exact: true })).toBeVisible();
  expect(writes).toHaveLength(3);
  expect(writes[2]).toEqual({
    schema_version: 'run-start-v1', mode: 'initial', operation_key: expect.any(String),
    expected_run_revision: 3, parent_attempt_id: null, cache_envelope_sha256: null,
  });
});

test('@author fixes a rejected input and invalidates a checked warning on edit', async ({ page }) => {
  const state = await mockControlPlane(page);
  const button = (name: string) => page.getByRole('button', { name, exact: true });
  await page.route('**/workflows/pack-1/validate', route => {
    state.validationModes.push(route.request().postDataJSON().mode);
    return route.fulfill({ json: {
      valid: false, snapshot_id: null, snapshot_sha256: null,
      issues: [{ severity: 'error', path: 'samples[0].sample', code: 'INVALID_NAME', message: 'Choose another sample name.' }],
    } });
  }, { times: 1 });
  await page.setViewportSize({ width: 390, height: 844 });
  await page.goto('/workflows/pack-1/new-run');
  await button('Review').click();
  await expect(button('Prepare run')).toBeInViewport({ ratio: 1 });
  await button('Prepare run').click();
  await expect(page.getByText('Input check failed')).toBeVisible();
  await expect(page.getByText('Choose another sample name.')).toBeVisible();
  await expect(button('Continue preparation')).toHaveCount(0);
  expect(state.createCount).toBe(0);
  expect(state.validationModes).toEqual(['issue_snapshot']);
  await button('Focus samples[0].sample').click();
  const field = page.locator('[data-cell="row-0:sample"]');
  await expect(field).toBeFocused();
  await field.fill('Renamed');
  await expect(page.getByText('Draft saved · revision 1')).toBeVisible();
  await page.route('**/workflows/pack-1/validate', route => {
    state.validationModes.push(route.request().postDataJSON().mode);
    return route.fulfill({ json: {
      valid: true, snapshot_id: 'snapshot-1', snapshot_sha256: 'b'.repeat(64),
      issues: [{ severity: 'warning', path: 'samples[0].sample', code: 'CHECK_NAME', message: 'Review this sample name.' }],
    } });
  }, { times: 1 });
  await button('Review').click();
  await button('Prepare run').click();
  await expect(page.getByText('Review this sample name.')).toBeVisible();
  await expect(page.getByText('Inputs checked', { exact: true })).toBeVisible();
  await expect(page.getByText('Snapshot snapshot-1')).toBeHidden();
  await page.getByText('Checked input details').press('Enter');
  await expect(page.getByText('Snapshot snapshot-1')).toBeVisible();
  await page.keyboard.press('Tab');
  await expect(button('Copy Snapshot SHA-256')).toBeFocused();
  await expect(button('Copy Snapshot SHA-256')).toBeInViewport({ ratio: 1 });
  await button('Copy Snapshot SHA-256').click({ trial: true });
  await expect(button('Continue preparation')).toBeInViewport({ ratio: 1 });
  await expect(page.getByText('Input check failed')).toHaveCount(0);
  await button('Edit inputs').click();
  await field.fill('Edited');
  await expect(page.getByText('Draft saved · revision 2')).toBeVisible();
  await button('Review').click();
  await expect(button('Continue preparation')).toHaveCount(0);
  await expect(page.getByText('Checked input details')).toHaveCount(0);
  await expect(button('Prepare run')).toBeEnabled();
  expect(state.validationModes).toEqual(['issue_snapshot', 'issue_snapshot']);
  expect(state.createCount).toBe(0);
  expect(state.startCount).toBe(0);
});

test('@author points to Runs after a reload without repeating a lost creation', async ({ page }) => {
  const state = await mockControlPlane(page);
  await page.route('**/workflows/pack-1/runs', route => {
    state.createCount += 1;
    return route.abort('connectionreset');
  });
  await page.goto('/workflows/pack-1/new-run');
  await page.getByRole('button', { name: 'Review', exact: true }).click();
  await page.getByRole('button', { name: 'Prepare run' }).click();
  await expect(page.getByRole('button', { name: 'Retry preparation' })).toBeEnabled();
  await page.reload();
  await page.getByRole('button', { name: 'Review', exact: true }).click();
  await expect(page.getByRole('button', { name: 'Retry preparation' })).toHaveCount(0);
  await page.getByRole('link', { name: 'Check Runs' }).click();
  await expect(page).toHaveURL(/\/runs$/);
  expect(state.validationModes).toEqual(['issue_snapshot']);
  expect(state.createCount).toBe(1);
  expect(state.startCount).toBe(0);
});

test('Runs finds a later run of the same workflow and opens its evidence and results without writing', async ({ page }) => {
  await mockControlPlane(page);
  const older = Array.from({ length: 100 }, (_, i) => ({
    ...run, run_id: `older-${i + 1}`, active_attempt_id: null, updated_at: '2026-12-10T00:00:00Z',
  }));
  const requests: string[] = [];
  const writes: string[] = [];
  page.on('request', request => {
    if (request.method() !== 'GET') writes.push(request.url());
  });
  let failOnce = true;
  const cursor = '9007199254740997';
  await page.route(/\/api\/v1\/runs(\?.*)?$/, route => {
    const { search } = new URL(route.request().url());
    requests.push(search);
    if (!search) return route.fulfill({ json: { runs: older, next_cursor: cursor } });
    if (failOnce) {
      failOnce = false;
      return route.fulfill({ status: 503, json: {} });
    }
    return route.fulfill({ json: { runs: [run], next_cursor: null } });
  });
  await page.goto('/runs');
  const main = page.getByRole('main');
  const nav = page.getByRole('navigation', { name: 'Workspace' });
  await expect(main.getByText('100 runs loaded')).toBeVisible();
  await expect(nav.getByRole('link', { name: 'Runs' })).toBeVisible();
  await expect(nav.getByText('Recent runs')).toHaveCount(0);
  await page.getByRole('button', { name: 'Search workspace' }).click();
  const dialog = page.getByRole('dialog');
  await expect(dialog.getByText(/only loaded runs/)).toBeVisible();
  await dialog.getByRole('textbox').fill('older-98');
  await expect(dialog.getByText('older-98')).toBeVisible();
  await page.keyboard.press('Escape');
  expect(requests).toEqual(['']);

  await main.getByRole('button', { name: 'Load more runs' }).click();
  await expect(main.getByRole('alert')).toContainText('Could not load more runs');
  await expect(main.getByRole('listitem')).toHaveCount(100);
  await main.getByRole('button', { name: 'Retry' }).press('Enter');
  const last = main.getByRole('listitem').last();
  await expect(last).toBeFocused();
  await expect(last).toBeInViewport();
  await expect(last.getByRole('link')).toHaveAttribute('href', '/runs/run-1?view=evidence');
  await expect(main.getByText('101 runs')).toBeVisible();
  await expect(main.getByRole('button')).toHaveCount(0);
  await main.getByRole('searchbox').fill(run.run_id);
  await expect(main.getByRole('listitem')).toHaveCount(1);
  await expect(last.getByRole('link')).toHaveAttribute('href', '/runs/run-1?view=evidence');
  expect(requests).toEqual(['', '?cursor=' + cursor, '?cursor=' + cursor]);
  await last.getByRole('link', { name: 'Run details' }).click();
  await expect(page).toHaveURL(/\/runs\/run-1\?view=evidence$/);
  await expect(page.getByRole('button', { name: 'UNASSIGNED FQC FAILED' })).toBeVisible();
  await page.getByText('Run information').click();
  await expect(page.getByRole('main').locator('header').getByText(run.run_id, { exact: true })).toBeVisible();
  await page.goBack();
  await last.getByRole('link').click();
  await page.getByRole('link', { name: 'Results', exact: true }).click();
  await expect(page).toHaveURL(/\/runs\/run-1\?view=handoff$/);
  await expect(page.getByText('SHA-256 Verified')).toBeVisible();
  expect(writes).toEqual([]);
});

test('record count, conditional column errors and changed settings follow the input schema', async ({ page }) => {
  const state = await mockControlPlane(page);
  await page.route('**/workflows/pack-1/schema', route => route.fulfill({ json: {
    ...schema, sample_schema: { ...schema.sample_schema, items: {
      ...schema.sample_schema.items,
      if: { properties: { layout: { const: 'PE' } }, required: ['layout'] },
      then: { properties: { fastq_2: { minLength: 1 } }, required: ['fastq_2'] },
    } },
  } }));
  await page.route('**/workflows/pack-1/intake-draft', route => route.fulfill({ json: {
    schema_version: 'intake-draft-workbench-v1', draft_id: 'draft-1', workflow_id: 'pack-1', pack_id: 'pack-1',
    revision: 5, contract_sha256: schema.contract_sha256, updated_at: run.updated_at,
    config: { threads: 16 }, options: { strict_inputs: false }, intake: {}, pairing_confirmation: null,
    sample_rows: [rows[0], { row_id: 'lane-2', cells: { sample: 'S00', layout: 'PE', fastq_1: 'opaque-ref-2' } }],
  } }));
  await page.goto('/workflows/pack-1/new-run');
  await expect(page.getByRole('heading', { name: '1 distinct sample · 2 records' })).toBeVisible();
  await expect(page.getByLabel('Changed settings')).toContainText('16');
  await expect(page.getByRole('spinbutton')).toHaveCount(0);
  await page.getByRole('button', { name: 'Focus samples[1].fastq_2' }).first().click();
  await expect(page.locator('[data-cell="lane-2:fastq_2"]')).toBeFocused();
  await page.getByRole('button', { name: 'Review', exact: true }).click();
  await expect(page.getByRole('button', { name: 'Prepare run' })).toBeDisabled();
  expect(state.putCount).toBe(0);
});

test('changing workflows drops late agent output and swaps both schema and draft', async ({ page }) => {
  let release!: () => void;
  const waitForAgent = new Promise<void>(resolve => { release = resolve; });
  const state = await mockControlPlane(page, true, { waitForAgent });
  const second = { ...workflow, workflow_id: 'pack-2', name: 'Record review' };
  const contract = 'f'.repeat(64);
  await page.route('**/api/v1/workflows/', route => route.fulfill({ json: { workflows: [workflow, second], environment } }));
  await page.route('**/workflows/pack-2/schema', route => route.fulfill({ json: {
    ...schema, contract_sha256: contract, sample_schema: { ...schema.sample_schema, items: {
      type: 'object', required: ['entry'], properties: { entry: { type: 'string' } }, additionalProperties: false,
    } },
  } }));
  await page.route('**/workflows/pack-2/intake-draft', route => route.fulfill({ json: {
    schema_version: 'intake-draft-workbench-v1', draft_id: 'other', workflow_id: 'pack-2', pack_id: 'pack-2',
    revision: 8, contract_sha256: contract, updated_at: run.updated_at,
    config: {}, options: {}, intake: {}, pairing_confirmation: null,
    sample_rows: [{ row_id: 'row-40', cells: { entry: 'other record' } }],
  } }));
  await page.goto('/workflows/pack-1/new-run');
  await expect(page.getByLabel('Sample 001 Sample')).toHaveValue('001');
  const agent = page.getByRole('button', { name: 'Agent', exact: true });
  await agent.click();
  await page.getByLabel('Request', { exact: true }).fill('Check this row.');
  await page.getByRole('button', { name: 'Send metadata-only request' }).click();
  await expect.poll(() => state.agentCount).toBe(1);
  await page.getByRole('link', { name: 'Workflows', exact: true }).click();
  await page.getByRole('article').filter({ hasText: second.name }).getByRole('link', { name: 'Resume Draft' }).click();
  await expect(page.getByRole('heading', { name: '1 record', exact: true })).toBeVisible();
  await expect(page.getByRole('dialog', { name: 'AgentDock' })).toHaveCount(0);
  await agent.click();
  release();
  await expect(page.getByText('Draft · rev 8')).toBeVisible();
  await expect(page.locator('[data-cell="row-40:entry"]')).toHaveValue('other record');
  await expect(page.locator('[data-cell="row-40:sample"]')).toHaveCount(0);
  await expect(page.getByLabel('Draft Patch Card')).toHaveCount(0);
  expect(state.putCount).toBe(0);
});

test('one invalid record blocks the entire proposal before showing a diff', async ({ page }) => {
  const state = await mockControlPlane(page, true, { invalidLayout: true });
  await page.goto('/workflows/pack-1/new-run');
  await expect(page.getByTestId('author-workbench')).toBeVisible();
  await page.getByRole('button', { name: 'Agent', exact: true }).click();
  await page.getByLabel('Request', { exact: true }).fill('Review both edits.');
  await page.getByRole('button', { name: 'Send metadata-only request' }).click();
  const card = page.getByLabel('Draft Patch Card');
  await expect(card.getByRole('alert')).toContainText('Record 42 · layout');
  await expect(card.getByRole('row')).toHaveCount(0);
  await expect(card.getByRole('button', { name: 'Apply all to draft' })).toBeDisabled();
  expect(state.putCount).toBe(0);
});

test('a patch received before a broken stream cannot be applied', async ({ page }) => {
  const state = await mockControlPlane(page, true, { interrupt: true });
  await page.goto('/workflows/pack-1/new-run');
  await expect(page.getByTestId('author-workbench')).toBeVisible();
  await page.getByRole('button', { name: 'Agent', exact: true }).click();
  await page.getByLabel('Request', { exact: true }).fill('Check the draft.');
  await page.getByRole('button', { name: 'Send metadata-only request' }).click();
  await expect(page.getByText(/stream ended before a terminal event/)).toBeVisible();
  await expect(page.getByLabel('Draft Patch Card')).toHaveCount(0);
  expect(state.putCount).toBe(0);
});

test('an old proposal stays disabled when a local edit changes the draft revision', async ({ page }) => {
  const state = await mockControlPlane(page, true);
  await page.goto('/workflows/pack-1/new-run');
  await expect(page.getByTestId('author-workbench')).toBeVisible();
  await page.getByRole('button', { name: 'Agent', exact: true }).click();
  await page.getByLabel('Request', { exact: true }).fill('Check the draft.');
  await page.getByRole('button', { name: 'Send metadata-only request' }).click();
  const apply = page.getByRole('button', { name: 'Apply all to draft' });
  await expect(apply).toBeEnabled();
  await page.locator('[data-cell="row-40:sample"]').fill('004');
  await expect(apply).toBeDisabled();
  await expect(page.getByText(/Draft saved · revision 1/)).toBeVisible();
  await expect(apply).toBeDisabled();
  expect(state.putCount).toBe(1);
  expect(state.putBodies[0]).not.toHaveProperty('commands');
});

test('@evidence distinguishes verification, run failure, resume and publication in the list and details', async ({ page }, info) => {
  await mockControlPlane(page);
  const base = {
    ...run, active_attempt_id: null, last_attempt_id: 'attempt-2', resume_eligible: false,
    parent_attempt_id: null, cache_envelope_sha256: null,
  };
  const cases = [
    { label: 'Verifying results', run: { ...base, run_id: 'run-6', state: 'verifying', active_attempt_id: 'attempt-2' } },
    { label: 'Verification failed', run: { ...base, run_id: 'run-5', state: 'verification_failed', active_attempt_id: 'attempt-2' } },
    { label: 'Run failed', run: { ...base, run_id: 'run-4', state: 'failed' } },
    { label: 'Resume available', run: { ...base, run_id: 'run-3', state: 'retryable', resume_eligible: true,
      parent_attempt_id: 'attempt-2', cache_envelope_sha256: 'b'.repeat(64) } },
    { label: 'Resume unavailable', run: { ...base, run_id: 'run-2', state: 'retryable', resume_reasons: ['CACHE_UNAVAILABLE'] } },
    { label: 'Results published', run: { ...base, run_id: 'run-1', state: 'succeeded', current_generation_id: 'gen-current' } },
  ];
  const runs = cases.map(item => item.run);
  await page.route('**/api/v1/runs', route => route.fulfill({ json: { runs, next_cursor: null } }));
  await page.route('**/api/v1/runs/*', route => route.fulfill({ json: {
    run: runs.find(item => route.request().url().endsWith('/' + item.run_id)),
    attempts: [{ attempt_id: 'attempt-1' }, { attempt_id: 'attempt-2' }],
  } }));
  await page.route('**/api/v1/runs/*/task-evidence*', route => {
    const url = new URL(route.request().url());
    const run_id = url.pathname.split('/').at(-2);
    const state = runs.find(item => item.run_id === run_id)?.state;
    const missing = state === 'succeeded';
    const items = state === 'failed' ? [failedTask] : state === 'verification_failed'
      ? [{ ...failedTask, execution: 'SUCCEEDED', exit_status: null }] : [];
    return route.fulfill({ json: {
      run_id, attempt_id: url.searchParams.get('attempt_id'), next_cursor: null, complete: !missing, items,
      issues: missing ? [{ code: 'TRACE_UNAVAILABLE', severity: 'error', message: 'Missing trace' }] : [],
    } });
  });

  await page.goto('/runs');
  const list = page.getByRole('main').getByRole('list');
  const rowFor = (id: string) => list.locator(`a[href^="/runs/${id}?"]`);
  const unpublished = 'Results from this run were not published.';
  for (const { run: current, label } of cases) {
    const row = rowFor(current.run_id);
    await expect(row.getByText(label, { exact: true })).toBeVisible();
    await expect(row.getByText(unpublished)).toHaveCount(current.state === 'verification_failed' ? 1 : 0);
  }
  await expect(list).not.toContainText(/verification_failed|retryable/);
  await page.screenshot({ path: info.outputPath('runs.png'), animations: 'disabled' });
  await page.getByRole('button', { name: 'Search workspace' }).click();
  await page.getByRole('textbox', { name: 'Search destinations' }).fill('verification_failed');
  await expect(page.getByRole('dialog').getByText('pack-1 · Verification failed')).toBeVisible();
  await page.keyboard.press('Escape');

  const status = page.getByRole('region', { name: 'Run status' });
  const resume = status.getByRole('button', { name: 'Resume same Run' });
  for (const { run: current, label } of cases) {
    await page.getByRole('navigation', { name: 'Workspace' }).getByRole('link', { name: 'Runs' }).click();
    await rowFor(current.run_id).click();
    if (current.state === 'succeeded') await page.getByRole('link', { name: 'Run details', exact: true }).click();
    await expect(status.getByRole('status').getByText(label, { exact: true })).toBeVisible();
    await expect(resume).toHaveCount(current.resume_eligible ? 1 : 0);
    if (current.state === 'verification_failed') {
      await expect(status.getByText(unpublished)).toBeVisible();
      await expect(status).not.toContainText(/Run failed|exit|QC|verification_failed/i);
      await expect(page.getByRole('button', { name: 'UNASSIGNED FQC SUCCEEDED' })).toBeVisible();
      await expect(page.getByRole('alert')).toHaveCount(0);
      await page.setViewportSize({ width: 390, height: 844 });
      expect(await page.evaluate(() => document.documentElement.scrollWidth)).toBeLessThanOrEqual(390);
      await page.screenshot({ path: info.outputPath('verification.png'), animations: 'disabled' });
      await page.setViewportSize({ width: 1440, height: 900 });
    }
    if (current.state === 'failed') await page.getByRole('button', { name: 'UNASSIGNED FQC FAILED' }).click();
    if (current.resume_eligible) {
      await expect(page.getByLabel('Task Inspector')).toHaveCount(0);
      await page.getByLabel('Attempt', { exact: true }).selectOption('attempt-1');
      await resume.click();
      const confirmation = page.getByRole('dialog');
      await expect(confirmation.getByText('attempt-2', { exact: true })).toBeVisible();
      await confirmation.getByRole('button', { name: 'Cancel' }).click();
    }
  }
  await expect(page.getByRole('alert')).toHaveText('Task evidence unavailable for this attempt.');
  await expect(status.getByText('Results published')).toBeVisible();
  await page.getByRole('link', { name: 'Results', exact: true }).click();
  await expect(page.getByLabel('Result version')).toHaveValue('gen-current');
  await expect(page.getByRole('region', { name: 'Result status' }).getByText('Results published')).toBeVisible();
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

test('@evidence shows neutral waiting notice and Show failed while queued, then Failed (0) when succeeded', async ({ page }, info) => {
  await mockControlPlane(page);
  let phase: 'queued' | 'succeeded' = 'queued';
  const queuedRun = {
    ...run, run_id: 'run-queued-1', workflow_id: 'pack-1', revision: 4, state: 'queued',
    active_attempt_id: 'attempt-2', parent_attempt_id: 'attempt-1', resume_eligible: false,
  };
  const succeededRun = {
    ...queuedRun, revision: 5, state: 'succeeded',
    active_attempt_id: null, last_attempt_id: 'attempt-2', current_generation_id: 'gen-2',
  };
  const succeededTasks = Array.from({ length: 9 }, (_, i) => ({
    ...failedTask, task_key: `task-${i + 1}`, sample_id: `S${i + 1}`, sample_attribution: 'TAG',
    execution: 'SUCCEEDED', exit_status: 0, log_artifact_id: null,
  }));

  await page.route('**/api/v1/runs/run-queued-1', (route) => route.fulfill({
    json: {
      run: phase === 'queued' ? queuedRun : succeededRun,
      attempts: [{ attempt_id: 'attempt-1' }, { attempt_id: 'attempt-2' }],
    },
  }));
  await page.route('**/api/v1/runs/run-queued-1/task-evidence*', (route) => {
    const attempt = new URL(route.request().url()).searchParams.get('attempt_id') ?? 'attempt-2';
    if (phase === 'queued' || attempt === 'attempt-1') {
      return route.fulfill({
        json: {
          run_id: 'run-queued-1', attempt_id: attempt, items: [], next_cursor: null, complete: false,
          issues: [{ code: 'TRACE_UNAVAILABLE', severity: 'error', message: 'Missing trace' }],
        },
      });
    }
    return route.fulfill({
      json: { run_id: 'run-queued-1', attempt_id: attempt, items: succeededTasks, next_cursor: null, complete: true, issues: [] },
    });
  });

  await page.goto('/runs/run-queued-1?view=evidence');
  await expect(page.getByText('Run queued')).toBeVisible();
  const showFailed = page.getByRole('button', { name: 'Show failed', exact: true });
  await expect(showFailed).toBeVisible();
  await expect(showFailed.locator('svg')).toHaveCount(0);
  await expect(page.getByText('Waiting for task report. Task evidence will appear once the active attempt finishes.')).toBeVisible();
  await expect(page.getByRole('alert')).toHaveCount(0);
  await page.screenshot({ path: info.outputPath('evidence-queued-waiting.png'), animations: 'disabled' });

  await page.getByLabel('Attempt', { exact: true }).selectOption('attempt-1');
  await expect(page.getByRole('alert')).toHaveText('Task evidence unavailable for this attempt.');

  phase = 'succeeded';
  await page.getByLabel('Attempt', { exact: true }).selectOption('attempt-2');
  await page.reload();
  await expect(page.getByText('Results published')).toBeVisible();
  const zeroFailed = page.getByRole('button', { name: 'Failed (0)', exact: true });
  await expect(zeroFailed).toBeVisible();
  await expect(zeroFailed.locator('svg')).toHaveCount(0);
  await expect(page.getByRole('button', { name: 'S1 FQC SUCCEEDED' })).toBeVisible();
});

test('@evidence enforces review gates on cancelled-without-attempt, verifying-trace, and filtered FAILED subsets', async ({ page }) => {
  await mockControlPlane(page);

  await page.route('**/api/v1/runs/run-cancelled-empty', (route) => route.fulfill({
    json: {
      run: {
        ...run, run_id: 'run-cancelled-empty', state: 'cancelled', revision: 6,
        active_attempt_id: null, parent_attempt_id: null, resume_eligible: false,
      },
      attempts: [],
    },
  }));
  await page.route('**/api/v1/runs/run-cancelled-empty/task-evidence*', (route) => route.fulfill({
    json: { run_id: 'run-cancelled-empty', attempt_id: '', items: [], next_cursor: null, complete: true, issues: [] },
  }));
  await page.goto('/runs/run-cancelled-empty?view=evidence');
  await expect(page.getByText('Run cancelled')).toBeVisible();
  await expect(page.getByRole('button', { name: 'Show failed', exact: true })).toBeVisible();
  await expect(page.getByRole('button', { name: 'Failed (0)', exact: true })).toHaveCount(0);

  await page.route('**/api/v1/runs/run-verifying-trace', (route) => route.fulfill({
    json: {
      run: {
        ...run, run_id: 'run-verifying-trace', state: 'verifying', revision: 6,
        active_attempt_id: 'attempt-2', parent_attempt_id: 'attempt-1', resume_eligible: false,
      },
      attempts: [{ attempt_id: 'attempt-2' }],
    },
  }));
  await page.route('**/api/v1/runs/run-verifying-trace/task-evidence*', (route) => route.fulfill({
    json: {
      run_id: 'run-verifying-trace', attempt_id: 'attempt-2', items: [], next_cursor: null, complete: false,
      issues: [{ code: 'TRACE_UNAVAILABLE', severity: 'error', message: 'Missing trace' }],
    },
  }));
  await page.goto('/runs/run-verifying-trace?view=evidence');
  await expect(page.getByText('Verifying results')).toBeVisible();
  await expect(page.getByRole('alert')).toHaveText('Task evidence unavailable for this attempt.');
  await expect(page.getByText(/Waiting for task report/)).toHaveCount(0);

  await page.route('**/api/v1/runs/run-subset-failed', (route) => route.fulfill({
    json: {
      run: {
        ...run, run_id: 'run-subset-failed', state: 'failed', revision: 6,
        active_attempt_id: null, last_attempt_id: 'attempt-2', parent_attempt_id: 'attempt-1', resume_eligible: false,
      },
      attempts: [{ attempt_id: 'attempt-2' }],
    },
  }));
  await page.route('**/api/v1/runs/run-subset-failed/task-evidence*', (route) => {
    const exec = new URL(route.request().url()).searchParams.get('execution');
    if (exec === 'FAILED') {
      return route.fulfill({
        json: { run_id: 'run-subset-failed', attempt_id: 'attempt-2', items: [failedTask], next_cursor: null, complete: true, issues: [] },
      });
    }
    return route.fulfill({
      json: {
        run_id: 'run-subset-failed', attempt_id: 'attempt-2',
        items: [{ ...failedTask, task_key: 'task-ok', execution: 'SUCCEEDED', exit_status: 0, sample_id: 'S1', sample_attribution: 'TAG' }],
        next_cursor: '1', complete: false, issues: [],
      },
    });
  });
  await page.goto('/runs/run-subset-failed?view=evidence');
  await expect(page.getByRole('button', { name: 'S1 FQC SUCCEEDED' })).toBeVisible();
  const showFailed = page.getByRole('button', { name: 'Show failed', exact: true });
  await showFailed.click();
  await expect(page.getByRole('button', { name: 'UNASSIGNED FQC FAILED' })).toBeVisible();
  await expect(showFailed).toHaveAttribute('aria-pressed', 'true');
  await expect(showFailed.locator('svg')).toHaveCount(0);
  await expect(page.getByRole('button', { name: /Failed \(/ })).toHaveCount(0);
});

test('@handoff verifies canonical bytes and retains a 410 historical tombstone', async ({ page }) => {
  await mockControlPlane(page);
  await page.goto('/runs/run-1?view=handoff');
  await expect(page.getByText('SHA-256 Verified')).toBeVisible();
  const status = page.getByRole('region', { name: 'Result status' });
  await expect(status.getByText('Run failed')).toBeVisible();
  await expect(status.getByRole('link', { name: /downloadable/ })).toHaveCount(0);
  await expect(status.getByText('Downstream handoff blocked')).toBeVisible();
  await expect(status.getByText('Sample membership is unknown for 1 measurement.')).toBeVisible();
  await page.getByLabel('Result version').selectOption('gen-old');
  await expect(page.getByText('Tombstone for gen-old')).toBeVisible();
  await expect(status).toHaveCount(0);
  await expect(page.getByText('410 GONE — Generation Reclaimed')).toBeVisible();
  await expect(page.getByText('Tombstone for gen-old')).toBeVisible();
});

test('batch download spans every page and keeps manual picks separate from all BigWig', async ({ page }) => {
  await mockControlPlane(page);
  const gen = 'gen-current';
  function file(artifact_id: string, filename: string, kind: string, id: string, format_profile: string) {
    return {
      artifact_id, filename, generation_id: gen, scope: { kind, id }, format_profile,
      role: format_profile === 'bigwig' ? 'signal' : 'summary', entity_level: kind,
      unit: 'unknown', scaling: 'none', protocol: 'unknown', size_bytes: Buffer.byteLength(artifact_id),
      sha256: createHash('sha256').update(artifact_id).digest('hex'),
    };
  }
  const results = [
    file('ctrl-signal', 'coverage.bw', 'sample', 'Control-01', 'bigwig'),
    file('ctrl-summary', 'summary.tsv', 'sample', 'Control-01', 'tsv'),
    file('test-signal', 'coverage.bw', 'sample', 'Treated-01', 'bigwig'),
    file('test-summary', 'summary.tsv', 'sample', 'Treated-01', 'tsv'),
    file('merged', 'combined.bigWig', 'experiment', 'Combined', 'bigwig'),
  ];
  const requests: string[] = [];
  await page.route('**/runs/run-1/artifacts**', (route) => {
    const url = new URL(route.request().url());
    if (url.searchParams.get('generation_id') === 'gen-old' && url.pathname.endsWith('/artifacts')) return route.fallback();
    expect(url.searchParams.get('generation_id')).toBe(gen);
    if (url.pathname.endsWith('/download')) {
      const id = url.pathname.split('/').at(-2)!;
      requests.push(id);
      return route.fulfill({ body: id, contentType: 'application/octet-stream' });
    }
    const offset = Number(url.searchParams.get('cursor'));
    return route.fulfill({ json: {
      generation_id: gen, artifacts: results.slice(offset, offset + 2),
      next_cursor: offset + 2 < results.length ? String(offset + 2) : null,
    } });
  });

  await page.goto('/runs/run-1?view=handoff');
  const files = page.getByRole('region', { name: 'Result files' });
  await files.getByRole('button', { name: 'Load all for batch download' }).click();
  const all = files.getByRole('button', { name: /Download all BigWig · 3/ });
  await expect(all).toBeEnabled();
  expect(requests).toEqual([]);
  await files.getByRole('checkbox', { name: 'Select Sample · Control-01' }).check();
  await files.getByLabel('File format').selectOption('bigwig');
  await expect(files.getByText(/1 selected outside filters/)).toBeVisible();
  await files.getByText('Review selected ZIP contents').click();
  await expect(files.getByText('download-manifest.json', { exact: true })).toBeVisible();
  await files.getByRole('button', { name: 'Remove samples/Control-01/summary.tsv' }).click();
  await expect(files.getByText(/selected outside filters/)).toHaveCount(0);
  await files.getByText('Review selected ZIP contents').click();
  await files.getByLabel('Search result files').fill('Treated');
  await expect(files.getByText(/1 selected outside filters/)).toBeVisible();

  const whole = page.waitForEvent('download');
  await all.click();
  const archive = await readResultZip(await whole);
  expect(requests).toEqual(['ctrl-signal', 'test-signal', 'merged']);
  expect(archive.manifest).toMatchObject({ run_id: 'run-1', generation_id: gen });
  expect(archive.files).toEqual(new Map([
    ['samples/Control-01/coverage.bw', Buffer.from('ctrl-signal')],
    ['samples/Treated-01/coverage.bw', Buffer.from('test-signal')],
    ['experiments/Combined/combined.bigWig', Buffer.from('merged')],
  ]));
  await expect(files.getByText(/ZIP sent to browser/)).toBeVisible();
  await expect(files.getByText(/1 selected outside filters/)).toBeVisible();
  await files.getByRole('checkbox', { name: 'Select matching files' }).check();
  await files.getByRole('button', { name: 'Reset filters' }).click();
  await expect(files.getByRole('checkbox', { name: 'Select Sample · Control-01' })).toHaveJSProperty('indeterminate', true);
  const manual = page.waitForEvent('download');
  await files.getByRole('button', { name: 'Download selected ZIP' }).click();
  const selected = await readResultZip(await manual);
  expect([...selected.files.keys()]).toEqual(['samples/Control-01/coverage.bw', 'samples/Treated-01/coverage.bw']);
  expect(selected.manifest.files).toHaveLength(2);
  expect(selected.manifest.files[0]).toMatchObject({ sample_id: 'Control-01', sha256: results[0].sha256 });
  for (const width of [390, 320, 1440]) {
    await page.setViewportSize({ width, height: 844 });
    await expect.poll(() => page.evaluate(() => document.documentElement.scrollWidth - window.innerWidth)).toBeLessThanOrEqual(0);
  }
  await page.getByLabel('Result version').selectOption('gen-old');
  await expect(page.getByText('Tombstone for gen-old')).toBeVisible();
  await expect(files).toHaveCount(0);
});

for (const name of ['AbortError', 'SecurityError']) {
  for (const stage of ['write', 'close'] as const) {
    test(`ZIP distinguishes picker ${name} from ${stage} failure`, async ({ page }) => {
      await mockControlPlane(page);
      const generation_id = 'gen-current';
      await page.route('**/runs/run-1/artifacts?*', route => route.fulfill({ json: {
        generation_id, next_cursor: null, artifacts: ['A', 'B'].map(id => ({
          artifact_id: id, generation_id, filename: 'counts.dat', size_bytes: 129 * 1024 ** 2,
          scope: { kind: 'sample', id }, entity_level: 'sample', role: 'output',
          unit: 'count', scaling: 'none', protocol: 'unknown',
        })),
      } }));
      await page.goto('/runs/run-1?view=handoff');
      const files = page.getByRole('region', { name: 'Result files' });
      const events = await page.evaluateHandle(({ name, stage }) => {
        // Stream the large fixture locally without sending it through Playwright.
        const fetch = window.fetch;
        const block = new Blob([new Uint8Array(1024 ** 2)]);
        window.fetch = (url, init) => String(url).endsWith('/artifacts/A/download?generation_id=gen-current')
          ? Promise.resolve(new Response(new Blob(Array(129).fill(block)))) : fetch(url, init);
        const calls: string[] = [];
        Object.assign(window, { showSaveFilePicker: async () => {
          calls.push('picker');
          if (calls.length === 1) throw new DOMException('Picker failed', name);
          return { createWritable: () => new WritableStream({
            [stage]() { calls.push(stage); throw new DOMException('Disk failed', name); },
          }) };
        } });
        return calls;
      }, { name, stage });

      await files.getByRole('checkbox', { name: 'Select Sample · A' }).check();
      const download = files.getByRole('button', { name: 'Download selected ZIP' });
      await download.click();
      const cancelled = name === 'AbortError';
      await expect(files.getByText(cancelled ? 'ZIP cancelled.' : 'File list ready. Choose where to save the ZIP.')).toBeVisible();
      await files.getByRole('button', { name: cancelled ? 'Retry same ZIP' : 'Choose save location' }).click();
      await expect(download).toBeEnabled();
      expect(await events.jsonValue()).toEqual(['picker', 'picker', stage]);
      expect(await files.getByRole('alert').allTextContents()).toEqual(['Could not create the ZIP. Try again.']);
      await expect(files.getByRole('button', { name: 'Retry same ZIP' })).toBeEnabled();
    });
  }
}

test('one-click BigWig waits for the last page, aborts a partial ZIP and retries a frozen inventory', async ({ page }) => {
  await mockControlPlane(page);
  const gen = 'gen-current';
  const downloads: string[] = [];
  page.on('download', (download) => downloads.push(download.suggestedFilename()));
  const fetched: string[] = [];
  let release!: () => void;
  const stalled = new Promise<void>((resolve) => { release = resolve; });
  await page.route('**/runs/run-1/artifacts**', async (route) => {
    const url = new URL(route.request().url());
    expect(url.searchParams.get('generation_id')).toBe(gen);
    const cursor = url.searchParams.get('cursor');
    if (!url.pathname.endsWith('/download')) {
      return route.fulfill({ json: {
        generation_id: gen, next_cursor: cursor ? null : 'next',
        artifacts: [{
          artifact_id: cursor ? 'b' : 'a', generation_id: gen, filename: 'coverage.bw', role: 'signal',
          scope: { kind: 'sample', id: cursor ? '样本二' : '样本一' }, format_profile: 'bigwig', size_bytes: 1,
          unit: 'unknown', protocol: 'unknown', entity_level: 'sample', scaling: 'none',
        }],
      } });
    }
    const id = url.pathname.split('/').at(-2)!;
    fetched.push(id);
    if (fetched.length === 2) await stalled;
    await route.fulfill({ body: id, contentType: 'application/octet-stream' });
  });
  await page.goto('/runs/run-1?view=handoff');
  const files = page.getByRole('region', { name: 'Result files' });
  await files.getByRole('button', { name: 'Download all BigWig', exact: true }).click();
  try {
    await expect(files.getByText(/Packing ZIP · 1\/2/)).toBeVisible();
    await files.getByRole('button', { name: 'Cancel ZIP' }).click();
    await expect(files.getByText('ZIP cancelled.')).toBeVisible();
    expect(downloads).toEqual([]);
  } finally {
    release();
  }
  await files.getByRole('checkbox', { name: 'Select file a' }).check();
  const original = 'Original ZIP · samples/样本一/coverage.bw · samples/样本二/coverage.bw';
  await expect(files.getByText(original)).toBeVisible();
  await expect(files.getByRole('button', { name: 'Retry same ZIP' })).toHaveAccessibleDescription(original);
  const done = page.waitForEvent('download');
  await files.getByRole('button', { name: 'Retry same ZIP' }).click();
  const zip = await readResultZip(await done);
  expect(fetched).toEqual(['a', 'b', 'a', 'b']);
  expect(downloads).toEqual(['helixweave-gen-current-bigwig.zip']);
  expect(zip.files).toEqual(new Map([
    ['samples/样本一/coverage.bw', Buffer.from('a')],
    ['samples/样本二/coverage.bw', Buffer.from('b')],
  ]));
});

for (const width of [1280, 390, 320]) {
  test(`same-name reports at ${width}px show the owner and download the matching original`, async ({ page }, info) => {
    await mockControlPlane(page);
    const generation_id = 'gen-current';
    await page.route('**/api/v1/runs/run-1', route => route.fulfill({ json: {
      run: { ...run, state: 'succeeded', current_generation_id: generation_id },
    } }));
    const reports = [
      { id: 'alpha', owner: 'S01' }, { id: 'beta', owner: 'S02' },
      { id: 'one', owner: 'S03' }, { id: 'two', owner: 'S03' },
    ];
    const artifacts = reports.map(({ id, owner }) => ({
      artifact_id: id, generation_id, filename: 'qc.html', role: 'qc_report', size_bytes: id.length,
      scope: { kind: 'sample', id: owner }, entity_level: 'sample', unit: 'unknown', scaling: 'none', protocol: 'unknown',
    }));
    const requested: string[] = [];
    await page.route('**/runs/run-1/artifacts**', route => {
      const url = new URL(route.request().url());
      expect(url.searchParams.get('generation_id')).toBe(generation_id);
      if (url.pathname.endsWith('/artifacts')) return route.fulfill({ json: { generation_id, artifacts, next_cursor: null } });
      const id = url.pathname.split('/').at(-2)!;
      requested.push(id);
      return route.fulfill({ body: id, contentType: 'application/octet-stream' });
    });
    await page.goto('/runs/run-1?view=handoff');
    const buttons = page.getByRole('region', { name: 'Reports' }).getByRole('button');
    await expect(buttons).toHaveCount(4);
    expect(requested).toEqual([]);
    await page.setViewportSize({ width, height: 844 });
    const status = page.getByRole('region', { name: 'Result status' });
    await expect(status.getByText('Results published')).toBeVisible();
    await expect(status.getByText('Sample membership is unknown for 1 measurement.')).toBeInViewport();
    await page.screenshot({ path: info.outputPath('reports-' + width + '.png'), animations: 'disabled' });
    await status.getByRole('link', { name: 'Reports and files' }).press('Enter');
    await expect(page.locator('#result-files')).toBeFocused();
    for (const { id, owner } of reports) {
      const label = 'Download report · qc.html · Sample · ' + owner + (owner === 'S03' ? ' · ' + id : '');
      const button = buttons.filter({ hasText: label });
      await expect(button).toBeVisible();
      // The accessibility-only artifact ID must not be the sole distinction.
      expect(await button.evaluate(el => {
        const copy = el.cloneNode(true) as HTMLElement;
        copy.querySelectorAll('.sr-only').forEach(node => node.remove());
        return copy.textContent;
      })).toBe(label);
      const download = page.waitForEvent('download');
      await button.click();
      const original = await download;
      expect(original.suggestedFilename()).toBe('qc.html');
      expect(await readFile(await original.path(), 'utf8')).toBe(id);
    }
    expect(await page.evaluate(() => document.documentElement.scrollWidth)).toBeLessThanOrEqual(width);
    expect(requested).toEqual(reports.map(file => file.id));
  });
}

test('QC file actions distinguish sample ownership from the metric source by keyboard', async ({ page }, info) => {
  const state = await mockControlPlane(page);
  const generation_id = 'gen-current';
  const metric = { sample_id: 'S1', scope: { kind: 'sample', id: 'S1' }, membership: 'unknown', reason_code: null };
  await page.route('**/runs/run-1/qc-metrics?*', route => route.fulfill({ json: {
    generation_id, matrix_columns: [], ready_handoff: false, metrics: [
      { ...metric, metric: 'Mapping ratio', value: '0.82', source_artifact_id: 'table', source_artifact_ids: ['table'] },
      { ...metric, metric: 'Depth', value: '12' },
    ],
  } }));
  const artifacts = [
    { artifact_id: 'one', filename: 'signal.bw', scope: metric.scope, format_profile: 'bigwig' },
    { artifact_id: 'ten', filename: 'signal.bw', scope: { kind: 'sample', id: 'S10' }, format_profile: 'bigwig' },
    { artifact_id: 'peaks', filename: 'peaks.bed', scope: { kind: 'experiment', id: 'S1' }, format_profile: 'bed' },
    { artifact_id: 'table', filename: 'summary.tsv', scope: { kind: 'run' }, format_profile: 'tsv' },
  ].map(file => ({
    ...file, generation_id, entity_level: file.scope.kind, role: file.format_profile,
    unit: 'unknown', scaling: 'none', protocol: 'unknown', size_bytes: file.artifact_id.length,
  }));
  const requests: string[] = [];
  await page.route('**/runs/run-1/artifacts**', route => {
    const url = new URL(route.request().url());
    expect(url.searchParams.get('generation_id')).toBe(generation_id);
    if (url.pathname.endsWith('/artifacts')) return route.fulfill({ json: { generation_id, artifacts, next_cursor: null } });
    const id = url.pathname.split('/').at(-2)!;
    requests.push(id);
    return route.fulfill({ body: id, contentType: 'application/octet-stream' });
  });
  await page.setViewportSize({ width: 390, height: 844 });
  await page.goto('/runs/run-1?view=handoff');
  const files = page.getByRole('region', { name: 'Result files' });
  const picked = files.getByRole('checkbox', { name: 'Select file table' });
  await picked.check();
  const row = page.getByRole('row', { name: /Mapping ratio/ });
  const sample = row.getByRole('button', { name: 'Sample files' });
  const source = row.getByRole('button', { name: 'Metric source' });
  const capture = async (name: string) => {
    expect(await page.evaluate(() => document.documentElement.scrollWidth - innerWidth)).toBe(0);
    expect(await row.evaluate(el => {
      const container = el.closest('table')!.parentElement!;
      return container.scrollWidth - container.clientWidth;
    })).toBe(0);
    await page.screenshot({ path: info.outputPath(name + '.png'), animations: 'disabled' });
  };
  await sample.focus();
  await expect(sample).toBeFocused();
  await capture('qc');
  await page.keyboard.press('Enter');
  await expect(files).toBeFocused();
  await expect(files.getByRole('heading')).toHaveText(['signal.bw']);
  await expect(files.getByRole('checkbox', { name: 'Select file one' })).not.toBeChecked();
  await expect(files.getByText(/1 selected outside filters/)).toBeVisible();
  await expect(files.getByRole('button', { name: /Download all BigWig · 2 files/ })).toBeEnabled();
  await capture('sample');
  await page.keyboard.press('Tab');
  await expect(files.getByRole('button', { name: 'Back to QC' })).toBeFocused();
  await page.keyboard.press('Enter');
  await expect(sample).toBeFocused();
  await page.keyboard.press('Tab');
  await expect(source).toBeFocused();
  await page.keyboard.press('Space');
  await expect(files).toBeFocused();
  await expect(files.getByRole('heading')).toHaveText(['summary.tsv']);
  await expect(picked).toBeChecked();
  await expect(files.getByRole('button', { name: 'Download summary.tsv (table)' })).toBeEnabled();
  await capture('source');
  expect(requests).toEqual([]);
  const all = page.waitForEvent('download');
  await files.getByRole('button', { name: /Download all BigWig · 2 files/ }).click();
  expect((await readResultZip(await all)).files).toEqual(new Map([
    ['samples/S1/signal.bw', Buffer.from('one')], ['samples/S10/signal.bw', Buffer.from('ten')],
  ]));
  const depth = page.getByRole('row', { name: /Depth/ });
  await expect(depth.getByText('Source not recorded')).toBeVisible();
  await expect(depth.getByRole('button', { name: 'Metric source' })).toHaveCount(0);
  await depth.getByRole('button', { name: 'Sample files' }).click();
  await expect(files.getByRole('heading')).toHaveText(['signal.bw']);
  const manual = page.waitForEvent('download');
  await files.getByRole('button', { name: 'Download selected ZIP' }).click();
  expect((await readResultZip(await manual)).files).toEqual(new Map([['run/summary.tsv', Buffer.from('table')]]));
  await files.getByRole('button', { name: 'Clear QC filter' }).click();
  await expect(files.getByRole('heading')).toHaveCount(4);
  await expect(picked).toBeChecked();
  await page.setViewportSize({ width: 1440, height: 900 });
  await sample.focus();
  await capture('desktop');
  await page.setViewportSize({ width: 320, height: 740 });
  await page.getByRole('button', { name: 'Switch to Dark Room' }).click();
  await depth.getByRole('button', { name: 'Sample files' }).focus();
  await capture('missing-source');
  expect(requests).toEqual(['one', 'ten', 'table']);
  expect(state.startCount).toBe(0);
});

test('reviewing a handoff warning reveals the first unknown measurement in a long list', async ({ page }) => {
  await mockControlPlane(page);
  const metrics = Array.from({ length: 60 }, (_, i) => ({
    sample_id: 'sample-' + i, membership: i === 45 ? 'unknown' : 'published',
    metric: 'metric-' + i, value: String(i), reason_code: null,
  }));
  await page.route('**/runs/run-1/qc-metrics*', route => route.fulfill({ json: {
    generation_id: 'gen-current', metrics, matrix_columns: [], ready_handoff: false,
  } }));
  await page.goto('/runs/run-1?view=handoff');
  const target = page.getByText('metric-45', { exact: true });
  await expect(target).toBeAttached();
  await expect(target).not.toBeInViewport();
  for (const width of [1440, 390]) {
    await page.setViewportSize({ width, height: 844 });
    await page.getByText('Quality checks · 60 measurements').click();
    await page.getByRole('button', { name: 'Review quality checks' }).click();
    await expect(target).toBeInViewport({ ratio: 1 });
    await expect(page.getByText('Quality checks · 60 measurements')).toBeFocused();
  }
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
  await page.getByLabel('Request', { exact: true }).fill('Propose a stable sample ID correction. ' + 'Review the changes. '.repeat(120));
  await page.getByRole('button', { name: 'Send metadata-only request' }).click();
  await expect(page.getByLabel('Draft Patch Card')).toBeVisible();
  await expect(page.getByRole('button', { name: 'Apply all to draft' })).toBeEnabled();
  await page.getByRole('button', { name: 'Apply all to draft' }).click();
  await expect(page.getByText('Draft updated. Previous snapshots are now stale. No run started.')).toBeInViewport({ ratio: 1 });
  await expect.poll(() => state.putCount).toBe(1);
  expect(state.putBodies[0]).toMatchObject({ schema_version: 'intake-patch-v1', proposal_id: 'proposal-1' });
  expect(state.agentContexts[0]).toEqual([expect.objectContaining({ description: 'draft' })]);
  expect(state.createCount).toBe(0);
  expect(state.startCount).toBe(0);
});

test('upstream navigation preserves draft values across Form and YAML', async ({ page }) => {
  const state = await mockControlPlane(page);
  await page.route('**/workflows/pack-1/schema', route => route.fulfill({ json: {
    ...schema, config_schema: {
      ...schema.config_schema,
      properties: { ...schema.config_schema.properties, mode: { type: 'string', enum: ['one', 'two'] } },
      'x-helixweave-parameters': [
        { group: 'Execution', name: 'threads', status: 'editable' },
        { group: 'Processing', name: 'mode', status: 'editable', choices: ['one', 'two', 'three'] },
        { group: 'Processing', name: 'locked', status: 'fixed', choices: ['a', 'b'], hidden: true },
      ],
    },
  } }));
  await page.goto('/workflows/pack-1/new-run');
  await page.getByRole('button', { name: 'Workflow settings' }).click();
  const threads = page.locator('#root_threads');
  await threads.fill('16');
  await page.locator('summary').filter({ hasText: 'Execution' }).click();
  await expect(threads).toBeHidden();
  await page.locator('#root_mode').selectOption('two');
  const search = page.getByLabel('Parameter search');
  await search.fill('--locked');
  await expect(page.getByText('Fixed by this Pack')).toBeVisible();
  await page.getByRole('button', { name: 'YAML', exact: true }).click();
  const editor = page.locator('.hw-yaml-editor .cm-content');
  await expect(editor).toContainText('threads: 16');
  await expect(editor).toContainText('mode: two');
  await expect(editor).not.toContainText('locked');
  await page.getByRole('button', { name: 'Form', exact: true }).click();
  await search.clear();
  await expect(threads).toHaveValue('16');
  await expect(page.locator('#root_mode')).toHaveValue('two');
  await expect(page.getByText(/Draft saved · revision [1-9]/)).toBeVisible();
  expect(state.putBodies.at(-1)).toMatchObject({ config: { threads: 16, mode: 'two' } });
  await page.getByRole('button', { name: 'YAML', exact: true }).click();
  await editor.press('ControlOrMeta+a');
  await page.keyboard.insertText('mode: one');
  await page.getByRole('button', { name: 'Form', exact: true }).click();
  await expect(threads).toHaveValue('');
  await expect(page.locator('#root_mode')).toHaveValue('one');
  await expect(page.getByText(/Draft saved · revision [1-9]/)).toBeVisible();
  expect(state.putBodies.at(-1)).toHaveProperty('config', { mode: 'one' });
});

test('nf-params.json applies reviewed overrides to a sparse draft and exports only those choices', async ({ page }) => {
  const state = await mockControlPlane(page, false, { emptyConfig: true });
  await page.route('**/workflows/pack-1/schema', route => route.fulfill({ json: {
    ...schema, config_schema: {
      ...schema.config_schema,
      properties: {
        ...schema.config_schema.properties,
        mode: { allOf: [{ type: 'string', enum: ['one', 'two', 'three'] }, { enum: ['one', 'two'] }], default: 'one' },
        count: { type: 'integer', default: 0 }, advanced: { type: 'boolean', default: true },
      },
      'x-helixweave-parameters': [
        { group: 'Execution', name: 'threads', status: 'editable' },
        { group: 'Processing', name: 'mode', status: 'editable', choices: ['one', 'two', 'three'] },
        { group: 'Processing', name: 'count', status: 'editable' },
        { group: 'Processing', name: 'advanced', status: 'editable', hidden: true },
        { group: 'Files', name: 'input', status: 'managed' },
      ],
    },
  } }));
  await page.goto('/workflows/pack-1/new-run');
  const settings = page.getByRole('button', { name: 'Workflow settings' });
  const summary = page.getByLabel('Changed settings');
  const exportButton = page.getByRole('button', { name: 'Export JSON' });
  await settings.click();
  await expect(exportButton).toBeDisabled();
  await expect(summary).toHaveCount(0);
  await expect(page.locator('#root_threads')).toHaveValue('');
  await page.getByLabel('Parameter search').fill('--input');
  const config = { mode: 'one', count: 0, advanced: false };
  const file = page.getByLabel('nf-params.json');
  await file.setInputFiles({
    name: 'nf-params.json', mimeType: 'application/json',
    buffer: Buffer.from(JSON.stringify({ ...config, input: 'site-specific', removed: 42 })),
  });
  const dialog = page.getByRole('dialog', { name: 'Review nf-params.json' });
  await expect(dialog).toContainText('3 to apply · 2 skipped');
  await expect(dialog).toContainText('managed by this site');
  await expect(dialog).toContainText('Unknown parameter');
  await expect(summary).toHaveCount(0);
  expect(state.putCount).toBe(0);
  await dialog.getByRole('button', { name: 'Apply changes' }).click();
  await expect(summary).toContainText('mode = "one" (explicit default)');
  await expect(summary).toContainText('count = 0 (explicit default)');
  await expect(summary).not.toContainText('Threads');
  await page.getByRole('button', { name: 'YAML', exact: true }).click();
  const yaml = page.locator('.hw-yaml-editor .cm-content');
  await expect(yaml).toContainText('advanced: false');
  await expect(yaml).not.toContainText('threads');
  await expect(page.getByText('Draft saved · revision 1')).toBeVisible();
  expect(state.putBodies[0]).toHaveProperty('config', config);
  expect(state.putBodies[0]).toHaveProperty('yaml_text', 'advanced: false\ncount: 0\nmode: one\n');

  await page.reload();
  await settings.click();
  await expect(page.locator('#root_advanced')).toHaveValue('false');
  await expect(page.locator('#root_mode')).toHaveValue('one');
  await expect(page.locator('#root_count')).toHaveValue('0');
  await expect(page.locator('#root_threads')).toHaveValue('');
  const [download] = await Promise.all([page.waitForEvent('download'), exportButton.click()]);
  expect(download.suggestedFilename()).toBe('nf-params.json');
  expect(JSON.parse(await readFile(await download.path(), 'utf8'))).toEqual(config);
  await file.setInputFiles(await download.path());
  await expect(dialog).toContainText('0 to apply · 3 skipped');
  await expect(dialog.getByRole('button', { name: 'Apply changes' })).toBeDisabled();
  expect(state.putCount).toBe(1);
  expect(state.createCount + state.startCount).toBe(0);
});

async function openNumberSettings(page: Page) {
  const state = await mockControlPlane(page);
  await page.route('**/workflows/pack-1/schema', route => route.fulfill({ json: {
    ...schema,
    config_schema: { ...schema.config_schema, properties: {
      ...schema.config_schema.properties, threshold: { type: 'number' },
    } },
    option_schema: { ...schema.option_schema, properties: {
      ...schema.option_schema.properties, scale: { type: 'number' },
    } },
  } }));
  await page.goto('/workflows/pack-1/new-run');
  const settings = page.getByRole('button', { name: 'Workflow settings' });
  await settings.click();
  const threshold = page.locator('#root_threshold');
  await threshold.fill('7.25');
  await expect(page.getByText('Draft saved · revision 1')).toBeVisible();
  return { state, settings, threshold };
}

test('numeric edits survive native filtering, partial selection and correction', async ({ page }) => {
  const { state, settings, threshold } = await openNumberSettings(page);
  await page.context().grantPermissions(['clipboard-read', 'clipboard-write'], { origin: new URL(page.url()).origin });
  const keys = page.keyboard;
  for (const literal of ['1e−2', '−0.25', '1,25', '1.2.3', 'NaN', 'Infinity']) {
    await threshold.press('ControlOrMeta+a');
    await page.evaluate(text => navigator.clipboard.writeText(text), literal);
    await keys.press('ControlOrMeta+v');
    await threshold.blur();
    await expect(threshold).toHaveValue(literal);
    await expect(threshold).toHaveAttribute('aria-invalid', 'true');
    await expect(page.getByText('Draft invalid · revision 1')).toBeVisible();
    await page.waitForTimeout(800);
    expect(state.putCount).toBe(1);
    await threshold.press('ControlOrMeta+a');
    await keys.insertText('7.25');
    await threshold.blur();
    await expect(threshold).toHaveAttribute('type', 'number');
  }
  await threshold.press('ControlOrMeta+a');
  await keys.type('1e−2', { delay: 12 });
  await expect(threshold).toHaveValue('1e−2');
  await expect(page.getByText('Draft invalid · revision 1')).toBeVisible();
  await threshold.press('ControlOrMeta+a');
  await keys.type('1.25e-2', { delay: 12 });
  await threshold.blur();
  await expect(page.getByText('Draft saved · revision 2')).toBeVisible();
  expect(state.putBodies[1]).toMatchObject({ config: { threshold: 0.0125 } });

  await page.reload();
  await settings.click();
  await expect(threshold).toHaveValue('0.0125');
  await threshold.focus();
  await keys.press('Home');
  await keys.press('ArrowRight');
  await keys.press('Shift+ArrowRight');
  await keys.insertText(',');
  await expect(threshold).toHaveValue('0,0125');
  await keys.type('8');
  await expect(threshold).toHaveValue('0,80125');
  await page.waitForTimeout(800);
  expect(state.putCount).toBe(2);
  await keys.press('ControlOrMeta+a');
  await keys.press('Backspace');
  await expect(page.getByText('Draft saved · revision 3')).toBeVisible();
  expect(state.putBodies[2]).not.toHaveProperty('config.threshold');
});

for (const mode of ['Form', 'YAML']) {
  test(mode + ' keeps invalid raw input separate from numbers in the local copy and summary', async ({ page }) => {
    const state = await mockControlPlane(page);
    await page.goto('/workflows/pack-1/new-run');
    await page.getByRole('button', { name: 'Workflow settings' }).click();
    if (mode === 'YAML') await page.getByRole('button', { name: 'YAML', exact: true }).click();
    const field = page.locator(mode === 'YAML' ? '.hw-yaml-editor .cm-content' : '#root_threads');
    const text = (mode === 'YAML' ? 'threads: ' : '') + '9007199254740993';
    await field.press('ControlOrMeta+a');
    await page.keyboard.type(text, { delay: 12 });
    await expect(page.getByText('Draft invalid · revision 0')).toBeVisible();
    await page.waitForTimeout(800);
    const summary = page.getByLabel('Changed settings');
    await expect(summary).toContainText('Invalid input (not saved)');
    await expect(summary).not.toContainText('900719925474099');
    await page.getByRole('button', { name: 'Export local copy' }).click();
    const exportDialog = page.getByRole('dialog', { name: 'Some edits may be missing from this copy.' });
    await expect(exportDialog).toBeVisible();
    const [download] = await Promise.all([
      page.waitForEvent('download'), exportDialog.getByRole('button', { name: 'Export anyway' }).click(),
    ]);
    const copy = JSON.parse(await readFile(await download.path(), 'utf8'));
    expect(copy.workbench.config).toEqual({ threads: 8 });
    expect(copy.invalid_inputs).toEqual({ [mode === 'YAML' ? 'yaml' : 'root_threads']: text });
    expect(state.putCount).toBe(0);
  });
}

test('bad number input cannot clear a field or be saved by editing another field', async ({ page }) => {
  const { state, settings, threshold } = await openNumberSettings(page);
  const scale = page.locator('#options_scale');
  const threads = page.locator('#root_threads');
  await threshold.selectText();
  await threshold.pressSequentially('1e400', { delay: 12 });
  expect(await threshold.evaluate((el: HTMLInputElement) => el.validity.badInput)).toBe(true);
  await expect(threshold).toHaveAttribute('aria-invalid', 'true');
  await expect(page.getByText('Draft invalid · revision 1')).toBeVisible();
  await page.waitForTimeout(1000);
  expect(state.putCount).toBe(1);
  await threads.fill('-9007199254740993');
  await scale.fill('1e-400');
  await threshold.fill('1.00000000000000001');
  await settings.click();
  await settings.click();
  for (const input of [threshold, threads, scale]) await expect(input).toHaveAttribute('aria-invalid', 'true');
  await expect(threshold).toHaveValue('1.00000000000000001');
  await threads.fill('42');
  await threshold.fill('1.25e-2');
  await page.waitForTimeout(1000);
  expect(state.putCount).toBe(1);
  await scale.fill('5e-324');
  await expect(page.getByText('Draft saved · revision 2')).toBeVisible();
  expect(state.putBodies[1]).toMatchObject({ base_revision: 1, config: { threads: 42, threshold: 0.0125 }, options: { scale: 5e-324 } });
  await threshold.fill('');
  await expect(page.getByText('Draft saved · revision 3')).toBeVisible();
  expect(state.putBodies[2]).not.toHaveProperty('config.threshold');
  await page.reload();
  await settings.click();
  await expect(threshold).toHaveValue('');
  await expect(threads).toHaveValue('42');
  await expect(scale).toHaveValue('5e-324');
  expect(state.putCount).toBe(3);
});

test('invalid YAML cancels a queued prefix and survives a late save until corrected', async ({ page }) => {
  const state = await mockControlPlane(page);
  let release!: () => void;
  const gate = new Promise<void>(resolve => { release = resolve; });
  await page.route('**/workflows/pack-1/intake-draft', async route => {
    if (route.request().method() === 'PUT') await gate;
    await route.fallback();
  });
  await page.goto('/workflows/pack-1/new-run');
  await page.getByRole('button', { name: 'Workflow settings' }).click();
  await page.getByRole('button', { name: 'YAML', exact: true }).click();
  const editor = page.locator('.hw-yaml-editor .cm-content');
  const replace = async (text: string) => {
    await editor.press('ControlOrMeta+a');
    await page.keyboard.insertText(text);
  };
  const alert = page.getByText('Correct the YAML in Workflow settings before continuing.');
  const firstPut = page.waitForRequest(r => r.method() === 'PUT' && r.url().endsWith('/intake-draft'));
  await replace('threads: 17');
  await firstPut;
  await replace('threads: 1.00000000000000001');
  await expect(alert).toBeVisible();
  release();
  await expect(page.getByText('Draft invalid · revision 1')).toBeVisible();
  await expect(editor).toHaveText('threads: 1.00000000000000001');
  for (const literal of ['9007199254740993', '1e400', '1e-400', '0.10000000000000001', '1e-', '1.5', '12: bad']) {
    await replace('threads: ');
    await page.keyboard.type(literal, { delay: 12 });
    await expect(alert).toBeVisible();
    await page.waitForTimeout(1000);
    await expect(alert).toBeVisible();
    await expect(editor).toHaveText('threads: ' + literal);
    await expect(page.getByText('Draft invalid · revision 1')).toBeVisible();
    expect(state.putCount).toBe(1);
  }
  await replace('threads: 42');
  await expect(page.getByText('Draft saved · revision 2')).toBeVisible();
  expect(state.putBodies).toMatchObject([
    { base_revision: 0, config: { threads: 17 } },
    { base_revision: 1, config: { threads: 42 }, yaml_text: 'threads: 42\n' },
  ]);
  await page.reload();
  await page.getByRole('button', { name: 'Workflow settings' }).click();
  await expect(page.locator('#root_threads')).toHaveValue('42');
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
  await expect(page.getByRole('spinbutton')).toHaveCount(0);
  await page.getByRole('button', { name: 'Workflow settings' }).click();
  const threads = page.getByRole('spinbutton').first();
  await expect(threads).toHaveValue('8');
  await page.getByRole('button', { name: 'Agent', exact: true }).click();
  await page.getByLabel('Request', { exact: true }).fill('Correct the selected sample label.');
  await page.getByRole('button', { name: 'Send metadata-only request' }).click();
  await page.getByRole('button', { name: 'Apply all to draft' }).click();
  await requestStarted;
  await expect(page.getByText('Applying all changes to the draft…')).toBeFocused();
  await threads.fill('16');
  await expect(threads).toHaveValue('16');
  release();
  await expect(page.getByText(/Draft updated/)).toBeInViewport({ ratio: 1 });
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
  await page.getByRole('button', { name: 'Show failed', exact: true }).click();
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
  await page.getByText('Manage this version').press('Enter');
  await page.getByRole('button', { name: 'Explicit delete…' }).click();
  await page.getByLabel('Type exact generation ID to authorize').fill('gen-current');
  await page.getByRole('button', { name: 'Authorize exact delete' }).click();
  await expect(page.getByLabel('Result version').locator('option:checked')).toContainText('deleted');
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
  await page.getByRole('button', { name: 'Workflow settings' }).click();
  await page.getByRole('spinbutton').first().fill('16');
  await expect(page.getByText(/409 REVISION\/CONTRACT CONFLICT/)).toBeVisible();
  await page.getByRole('button', { name: /Review/ }).click();
  await expect(page.getByRole('button', { name: 'Prepare run' })).toBeDisabled({ timeout: 1500 });
});

test('@author edits independent replicate columns across virtual windows on a narrow screen', async ({ page }) => {
  const sampleRows = rows.map(row => ({ ...row, cells: { ...row.cells, bio: '1', tech: '01' } }));
  const state = await mockControlPlane(page, false, { sampleRows });
  const { items } = schema.sample_schema;
  await page.route('**/workflows/pack-1/schema', route => route.fulfill({ json: {
    ...schema, sample_schema: { ...schema.sample_schema, items: { ...items, properties: {
      bio: { type: 'integer', title: 'Biological replicate' },
      tech: { type: 'string', title: 'Technical replicate', enum: ['01', '02'] },
      ...items.properties,
    } } },
  } }));
  await page.setViewportSize({ width: 390, height: 844 });
  await page.goto('/workflows/pack-1/new-run');
  const sheet = page.getByLabel('Virtual sample sheet');
  const record = (n: number) => sheet.getByLabel(`Select record ${n} for editing`);
  await record(41).press('Space');
  await sheet.evaluate(el => { el.scrollTop = el.scrollHeight; el.scrollLeft = el.scrollWidth; });
  await expect(record(41)).toHaveCount(0);
  await sheet.scrollIntoViewIfNeeded();
  await expect(record(96)).toBeInViewport({ ratio: 1 });
  await record(96).check();
  const edit = page.getByRole('button', { name: 'Edit selected' });
  const dialog = page.getByRole('dialog');
  await edit.press('Enter');
  await expect(dialog.getByLabel('Column')).toBeFocused();
  await expect(dialog).toContainText('Records #41, #96');
  await dialog.getByLabel('Column').selectOption('bio');
  await dialog.getByLabel('Value · integer').fill('3');
  await page.keyboard.press('Escape');
  await expect(edit).toBeFocused();
  expect(state.putCount).toBe(0);

  await edit.click();
  await dialog.getByLabel('Column').selectOption('bio');
  await dialog.getByLabel('Value · integer').fill('3');
  await dialog.getByRole('button', { name: 'Apply to 2 records' }).click();
  await expect(page.getByText('Draft saved · revision 1')).toBeVisible();
  expect(state.putBodies[0]).toHaveProperty('sample_rows', sampleRows.map(row =>
    ['row-40', 'row-95'].includes(row.row_id) ? { ...row, cells: { ...row.cells, bio: '3' } } : row));
  await sheet.evaluate(el => { el.scrollTop = 0; el.scrollLeft = 0; });
  await expect(record(41)).toBeChecked();
  await edit.click();
  await dialog.getByLabel('Column').selectOption('tech');
  await dialog.getByLabel('Value · string').selectOption({ label: '02' });
  expect(await dialog.evaluate(el => el.scrollWidth <= el.clientWidth)).toBe(true);
  await dialog.getByRole('button', { name: 'Apply to 2 records' }).press('Enter');
  await expect(page.getByText('Draft saved · revision 2')).toBeVisible();
  expect(await page.evaluate(() => document.documentElement.scrollWidth)).toBeLessThanOrEqual(390);
  expect(state.putBodies.at(-1)).toHaveProperty('sample_rows', sampleRows.map(row =>
    ['row-40', 'row-95'].includes(row.row_id) ? { ...row, cells: { ...row.cells, bio: '3', tech: '02' } } : row));
  expect(state.validationModes).toEqual([]);
  expect(state.createCount).toBe(0);
});
