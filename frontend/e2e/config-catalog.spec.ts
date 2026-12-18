import { readFile } from 'node:fs/promises';
import { expect, type Page, test } from '@playwright/test';

const environment = {
  container_ready: 1,
  container_total: 1,
  isolation_level: 'cgroup_v2',
  cleanup_scope: 'local_controller',
  reference_ready: true,
  intake_root_count: 1,
  issues: [],
};

const workflow = {
  workflow_id: 'pack-catalog',
  name: 'Catalog Parameter Pack',
  version: '1.0.0',
  upstream: 'Synthetic Upstream 1.0',
  engine: 'local',
  tier: 1,
  ready: true,
  offline_ready: true,
  reference_ready: true,
  hooks: ['validate'],
  draft: { sample_count: 1, updated_at: '2026-12-18T00:00:00Z' },
  readiness_reasons: [],
};

const contractSha = 'a'.repeat(64);

const schema = {
  schema_version: '1.1.0',
  schema_dialect: 'https://json-schema.org/draft/2020-12/schema',
  contract_sha256: contractSha,
  coverage: { config: 'partial', samples: 'complete', options: 'complete' },
  authoring_modes: { config: ['schema_form', 'yaml'], samples: ['tsv_upload', 'inline_table'], options: ['schema_form'] },
  input_modes: { config: ['object'], samples: ['inline_rows'], options: ['object'] },
  limits: {
    max_request_bytes: 2_097_152,
    max_sample_rows: 2_000,
    max_sample_columns: 64,
    max_sample_column_name_length: 128,
    max_sample_cell_length: 4_096,
  },
  config_schema: {
    $schema: 'https://json-schema.org/draft/2020-12/schema',
    type: 'object',
    title: 'Pipeline parameters',
    required: ['strandedness'],
    additionalProperties: false,
    properties: {
      strandedness: {
        type: 'string',
        title: 'Library strandedness',
        enum: ['auto', 'forward', 'reverse'],
      },
      aligner: {
        allOf: [
          { type: 'string', title: 'Alignment engine', enum: ['star_salmon', 'hisat2', 'legacy_rsem'], default: 'star_salmon' },
          { enum: ['star_salmon', 'hisat2'] },
        ],
      },
      min_trimmed_reads: {
        type: 'integer',
        title: 'Minimum trimmed reads',
        minimum: 0,
        default: 10000,
        examples: [0, 1000, 10000],
      },
      skip_trimming: {
        type: 'boolean',
        title: 'Skip adapter trimming',
        default: false,
      },
      extra_threads: {
        type: 'integer',
        title: 'Extra worker threads',
        minimum: 1,
        maximum: 64,
        default: 4,
        examples: [2, 8],
      },
      save_reference: {
        type: 'boolean',
        title: 'Save intermediate reference',
        default: true,
      },
      unconfigured_hidden: {
        type: 'string',
        title: 'Hidden debug tag',
        default: 'omit',
      },
    },
    'x-helixweave-parameters': [
      { name: 'strandedness', group: 'Core options', status: 'editable' },
      { name: 'aligner', group: 'Core options', status: 'editable', choices: ['star_salmon', 'hisat2', 'legacy_rsem'] },
      { name: 'min_trimmed_reads', group: 'Read trimming', status: 'editable' },
      { name: 'skip_trimming', group: 'Read trimming', status: 'editable' },
      { name: 'extra_threads', group: 'Tuning', status: 'editable', hidden: true },
      { name: 'save_reference', group: 'Tuning', status: 'editable', hidden: true },
      { name: 'unconfigured_hidden', group: 'Tuning', status: 'editable', hidden: true },
      { name: 'locked_mode', group: 'Site & controlled', status: 'fixed', choices: ['standard', 'strict'] },
      { name: 'input', group: 'Site & controlled', status: 'managed' },
      { name: 'genome_index', group: 'Site & controlled', status: 'reference' },
      { name: 'unmapped_flag', group: 'Site & controlled', status: 'unmapped', hidden: true },
    ],
  },
  option_schema: {
    $schema: 'https://json-schema.org/draft/2020-12/schema',
    type: 'object',
    properties: {},
    additionalProperties: false,
  },
  sample_schema: {
    $schema: 'https://json-schema.org/draft/2020-12/schema',
    type: 'array',
    minItems: 1,
    maxItems: 2_000,
    items: {
      type: 'object',
      required: ['sample'],
      additionalProperties: false,
      properties: { sample: { type: 'string', minLength: 1 } },
    },
  },
};

async function setupCatalogDraft(
  page: Page,
  initialConfig: Record<string, unknown>,
  catalogSchema: Record<string, unknown> = schema,
) {
  let draft = {
    schema_version: 'intake-draft-workbench-v1',
    draft_id: 'draft-catalog-1',
    workflow_id: workflow.workflow_id,
    pack_id: workflow.workflow_id,
    revision: 1,
    contract_sha256: contractSha,
    updated_at: '2026-12-18T00:00:00Z',
    config: initialConfig,
    options: {},
    yaml_text: '',
    reference_profile_revision_id: null,
    sample_rows: [{ row_id: 'row-1', cells: { sample: 'SYN-01' } }],
    intake: {},
    pairing_confirmation: null,
  };
  const telemetry = { putCount: 0, putConfigs: [] as Record<string, unknown>[], createCount: 0 };

  await page.route('**/api/v1/**', async (route) => {
    const request = route.request();
    const path = new URL(request.url()).pathname;
    const method = request.method();
    const json = (body: unknown, status = 200) =>
      route.fulfill({ status, contentType: 'application/json', body: JSON.stringify(body) });

    if (path === '/api/v1/auth/session') {
      return json({
        ok: true,
        setup_required: false,
        authenticated: true,
        principal: { user_id: 'user-1', username: 'researcher', role: 'member' },
      });
    }
    if (path === '/api/v1/viewer-config') return json({ viewer_url: '/viewer.html', agent_slots: [] });
    if (path === `/api/v1/workflows/${workflow.workflow_id}`) return json({ workflow, environment });
    if (path === `/api/v1/workflows/${workflow.workflow_id}/schema`) return json(catalogSchema);
    if (path === `/api/v1/workflows/${workflow.workflow_id}/intake-draft` && method === 'GET') return json(draft);
    if (path === `/api/v1/workflows/${workflow.workflow_id}/intake-draft` && method === 'PUT') {
      telemetry.putCount += 1;
      const body = request.postDataJSON();
      if (body.schema_version === 'intake-patch-v1') {
        const nextConfig = { ...draft.config };
        for (const command of body.commands) {
          if (command.type === 'set_config' && Array.isArray(command.path) && command.path.length === 1) {
            nextConfig[command.path[0]] = command.value;
          }
        }
        draft = { ...draft, config: nextConfig, revision: draft.revision + 1 };
      } else {
        draft = { ...draft, config: body.config, yaml_text: body.yaml_text ?? draft.yaml_text, revision: draft.revision + 1 };
      }
      telemetry.putConfigs.push(draft.config);
      return json(draft);
    }
    if (path === `/api/v1/workflows/${workflow.workflow_id}/runs` && method === 'POST') {
      telemetry.createCount += 1;
      return json({ ok: false }, 500);
    }
    return json({ ok: false, issues: [] }, 404);
  });

  return telemetry;
}

test('highlights required and set parameters, resets single items, and syncs Form, Split YAML and Agent proposal without stray writes', async ({ page }, testInfo) => {
  const telemetry = await setupCatalogDraft(page, {
    aligner: 'star_salmon',
    min_trimmed_reads: 0,
    skip_trimming: false,
    save_reference: true,
  });

  await page.setViewportSize({ width: 1440, height: 900 });
  await page.goto(`/workflows/${workflow.workflow_id}/new-run`);
  await page.getByRole('button', { name: 'Workflow settings' }).click();

  const summary = page.getByRole('region', { name: 'Parameter summary' });
  await expect(summary).toBeVisible();
  await expect(summary).toContainText('1 needs attention');
  await expect(summary).toContainText('1 required');
  await expect(summary).toContainText('4 set by you');
  await expect(summary).toContainText('1 modified, 3 explicit default');
  await expect(page.locator('#root_save_reference')).toHaveValue('true');
  await expect(page.locator('#root_unconfigured_hidden')).toHaveCount(0);

  // Toggling view filters, searching, and expanding controls must not write to the draft.
  await page.getByLabel('Required & set only').check();
  await expect(page.locator('#root_extra_threads')).toHaveCount(0);
  await page.getByLabel('Required & set only').uncheck();
  await page.getByLabel('All upstream').check();
  await expect(page.getByText('--locked_mode')).toBeVisible();
  await expect(page.getByText('Fixed by this Pack')).toBeVisible();
  await page.getByLabel(/Show hidden/).check();
  await expect(page.locator('#root_unconfigured_hidden')).toBeVisible();
  await expect(page.getByText('--unmapped_flag')).toBeVisible();
  await page.getByLabel(/Show hidden/).uncheck();
  await page.getByLabel('All upstream').uncheck();
  await page.getByLabel('Parameter search').fill('--locked_mode');
  await expect(page.getByText('Fixed by this Pack')).toBeVisible();
  await page.getByLabel('Parameter search').clear();
  expect(telemetry.putCount).toBe(0);

  await page.screenshot({ path: testInfo.outputPath('catalog-desktop-lab-day.png'), fullPage: false });

  // Direct selection for required field without typing, then single-item reset of aligner.
  await page.locator('#root_strandedness').selectOption('auto');
  await page.getByRole('button', { name: 'Reset aligner to default' }).click();
  await expect(page.getByText('--aligner').locator('..').locator('..')).toContainText('Using default');
  await expect(page.locator('#root_min_trimmed_reads')).toHaveValue('0');
  await expect(page.locator('#root_skip_trimming')).toHaveValue('false');
  await expect(page.locator('#root_save_reference')).toHaveValue('true');

  // Split mode shares state with real CodeMirror YAML and supports single-item reset of hidden explicit default.
  await page.getByRole('button', { name: 'Split', exact: true }).click();
  const yaml = page.locator('.hw-yaml-editor .cm-content');
  await expect(yaml).toContainText('min_trimmed_reads: 0');
  await expect(yaml).toContainText('skip_trimming: false');
  await expect(yaml).toContainText('save_reference: true');
  await page.getByRole('button', { name: 'Reset save_reference to default' }).click();
  await expect(yaml).not.toContainText('save_reference');
  await expect(yaml).toContainText('min_trimmed_reads: 0');
  await expect(yaml).toContainText('skip_trimming: false');
  await expect(page.getByText(/Draft saved · revision [1-9]/)).toBeVisible();

  // Switch back to Form and import a synthetic Agent proposal for an advanced parameter without dropping 0/false.
  await page.getByRole('button', { name: 'Form', exact: true }).click();
  const revisionText = await page.getByText(/Draft saved · revision \d+/).textContent();
  const currentRevision = Number(revisionText?.match(/revision (\d+)/)?.[1] ?? 1);
  await page.getByRole('button', { name: 'Import proposal' }).click();
  await page.getByLabel('Proposal JSON').fill(JSON.stringify({
    schema_version: 'intake-patch-v1',
    proposal_id: 'prop-1',
    agent_id: 'synthetic-agent',
    draft_id: 'draft-catalog-1',
    base_revision: currentRevision,
    contract_sha256: contractSha,
    commands: [{ type: 'set_config', path: ['extra_threads'], value: 8 }],
  }));
  await page.getByRole('button', { name: 'Preview changes' }).click();
  await page.getByRole('button', { name: 'Apply all to draft' }).click();
  await expect(page.locator('#root_extra_threads')).toHaveValue('8');
  await expect(page.locator('#root_min_trimmed_reads')).toHaveValue('0');
  await expect(page.locator('#root_skip_trimming')).toHaveValue('false');
  expect(telemetry.putConfigs.at(-1)).toEqual({
    strandedness: 'auto',
    min_trimmed_reads: 0,
    skip_trimming: false,
    extra_threads: 8,
  });
  expect(telemetry.createCount).toBe(0);
});

test('exposes invalid and controlled overrides, supports keyboard jump and reset, and fits narrow 390px and Dark Room', async ({ page }, testInfo) => {
  const telemetry = await setupCatalogDraft(page, {
    strandedness: 'forward',
    aligner: 'legacy_rsem',
    locked_mode: 'standard',
    stale_unknown: 99,
  });

  await page.setViewportSize({ width: 390, height: 844 });
  await page.goto(`/workflows/${workflow.workflow_id}/new-run`);
  await page.getByRole('button', { name: 'Workflow settings' }).click();

  const summary = page.getByRole('region', { name: 'Parameter summary' });
  await expect(summary).toContainText('3 need attention');
  await expect(summary).toContainText('Undeclared key stale_unknown = 99');
  await expect(page.getByText('Saved value "legacy_rsem"')).toBeVisible();
  await expect(page.locator('[data-catalog-param="locked_mode"]').getByText('Read-only override', { exact: true })).toBeVisible();
  expect(await page.evaluate(() => document.documentElement.scrollWidth)).toBeLessThanOrEqual(390);
  await page.locator('[data-catalog-param="aligner"]').evaluate(el => el.scrollIntoView({ block: 'center' }));
  await page.screenshot({ path: testInfo.outputPath('catalog-narrow-390-lab-day.png'), fullPage: false });

  // Collapse Core options with keyboard, then jump from summary chip and reset aligner via keyboard.
  const coreSummary = page.locator('summary').filter({ hasText: 'Core options' });
  await coreSummary.focus();
  await page.keyboard.press('Enter');
  await expect(page.locator('#root_aligner')).toBeHidden();

  await summary.getByRole('button', { name: /Alignment engine/ }).click();
  await expect(page.locator('#root_aligner')).toBeVisible();
  await expect(page.locator('#root_aligner')).toBeFocused();

  await page.getByRole('button', { name: 'Reset aligner to default' }).focus();
  await page.keyboard.press('Enter');
  await expect(page.locator('#root_aligner')).toBeFocused();
  await expect(page.getByText('Saved value "legacy_rsem"')).toHaveCount(0);

  // Remove controlled and undeclared overrides cleanly.
  await page.getByRole('button', { name: 'Remove locked_mode override' }).click();
  await page.getByRole('button', { name: 'Remove stale_unknown' }).click();
  await expect(page.getByText('Read-only override')).toHaveCount(0);
  await expect(page.getByText('Undeclared key stale_unknown')).toHaveCount(0);
  await expect(page.getByText(/Draft saved · revision [1-9]/)).toBeVisible();
  expect(telemetry.putConfigs.at(-1)).toEqual({ strandedness: 'forward' });

  // Verify Dark Room theme at desktop 1440px.
  await page.setViewportSize({ width: 1440, height: 900 });
  await page.getByRole('button', { name: 'Switch to Dark Room' }).click();
  await expect(page.locator('html')).toHaveAttribute('data-theme', 'dark-room');
  await expect(summary.locator('button').first()).toHaveCSS('background-color', 'rgb(30, 30, 31)');
  await page.getByRole('heading', { name: 'Parameters', exact: true }).scrollIntoViewIfNeeded();
  await page.screenshot({ path: testInfo.outputPath('catalog-desktop-dark-room.png'), fullPage: false, animations: 'disabled' });
});

test('keeps sibling invalid input isolated when resetting a prefix-matching parameter or choosing an example', async ({ page }) => {
  const siblingSchema = {
    ...schema,
    config_schema: {
      $schema: 'https://json-schema.org/draft/2020-12/schema',
      type: 'object',
      title: 'Pipeline parameters',
      additionalProperties: false,
      properties: {
        count: { type: 'integer', title: 'Count', minimum: 1, default: 1, examples: [1, 4] },
        count_limit: { type: 'integer', title: 'Count limit', minimum: 1 },
        size: { type: 'integer', title: 'Batch size', default: 5 },
      },
      'x-helixweave-parameters': [
        { name: 'count', group: 'Execution', status: 'editable' },
        { name: 'count_limit', group: 'Execution', status: 'editable' },
        { name: 'size', group: 'Execution', status: 'editable' },
      ],
    },
  };

  async function enterInvalidCountLimit() {
    await page.goto(`/workflows/${workflow.workflow_id}/new-run`);
    await page.getByRole('button', { name: 'Workflow settings' }).click();
    const limitInput = page.locator('#root_count_limit');
    await limitInput.click();
    await limitInput.press('ControlOrMeta+a');
    await page.keyboard.type('2.5', { delay: 12 });
    await limitInput.press('Tab');

    const limitRow = page.locator('[data-catalog-param="count_limit"]');
    const countRow = page.locator('[data-catalog-param="count"]');
    await expect(limitRow).toContainText('Invalid input');
    await expect(limitRow.getByRole('alert')).toContainText('whole number');
    await expect(countRow).toContainText('Modified');
    await expect(countRow).not.toContainText('Invalid input');
    await expect(page.getByRole('button', { name: 'YAML', exact: true })).toBeDisabled();
  }

  async function exportLocalCopy() {
    await page.getByRole('button', { name: 'Export local copy' }).click();
    const dialog = page.getByRole('dialog', { name: 'Some edits may be missing from this copy.' });
    await expect(dialog).toBeVisible();
    const [download] = await Promise.all([
      page.waitForEvent('download'),
      dialog.getByRole('button', { name: 'Export anyway' }).click(),
    ]);
    return JSON.parse(await readFile(await download.path(), 'utf8'));
  }

  // Path 1: Resetting `count` via keyboard must not clear `root_count_limit` or flush `count_limit=2`.
  const resetTelemetry = await setupCatalogDraft(page, { count: 3, count_limit: 7, size: 10 }, siblingSchema);
  await enterInvalidCountLimit();
  const initialCopy = await exportLocalCopy();
  expect(initialCopy.workbench.config.count_limit).toBe(7);
  expect(initialCopy.invalid_inputs).toEqual({ root_count_limit: '2.5' });
  expect(resetTelemetry.putCount).toBe(0);

  await page.getByRole('button', { name: 'Reset count to default' }).focus();
  await page.keyboard.press('Enter');
  await expect(page.locator('#root_count')).toBeFocused();
  await expect(page.locator('[data-catalog-param="count"]')).toContainText('Using default');
  await expect(page.locator('[data-catalog-param="count"]')).not.toContainText('Invalid input');
  await expect(page.locator('#root_count_limit')).toHaveValue('2.5');
  await expect(page.locator('[data-catalog-param="count_limit"]')).toContainText('Invalid input');
  await expect(page.locator('[data-catalog-param="count_limit"]').getByRole('alert')).toContainText('whole number');
  await expect(page.getByRole('button', { name: 'YAML', exact: true })).toBeDisabled();
  await page.waitForTimeout(800);
  expect(resetTelemetry.putCount).toBe(0);

  const afterResetCopy = await exportLocalCopy();
  expect(afterResetCopy.workbench.config).toEqual({ count_limit: 7, size: 10 });
  expect(afterResetCopy.invalid_inputs).toEqual({ root_count_limit: '2.5' });

  // Path 2: Selecting an example on `count` must likewise keep `root_count_limit` isolated until corrected.
  await page.unrouteAll({ behavior: 'ignoreErrors' });
  const exampleTelemetry = await setupCatalogDraft(page, { count: 3, count_limit: 7, size: 10 }, siblingSchema);
  await enterInvalidCountLimit();
  await page.locator('[data-catalog-param="count"]').getByRole('button', { name: '4', exact: true }).click();
  await expect(page.locator('#root_count')).toHaveValue('4');
  await expect(page.locator('[data-catalog-param="count"]')).toContainText('Modified');
  await expect(page.locator('[data-catalog-param="count"]')).not.toContainText('Invalid input');
  await expect(page.locator('#root_count_limit')).toHaveValue('2.5');
  await expect(page.locator('[data-catalog-param="count_limit"]')).toContainText('Invalid input');
  await expect(page.locator('[data-catalog-param="count_limit"]').getByRole('alert')).toContainText('whole number');
  await expect(page.getByRole('button', { name: 'YAML', exact: true })).toBeDisabled();
  await page.waitForTimeout(800);
  expect(exampleTelemetry.putCount).toBe(0);

  const afterExampleCopy = await exportLocalCopy();
  expect(afterExampleCopy.workbench.config).toEqual({ count: 4, count_limit: 7, size: 10 });
  expect(afterExampleCopy.invalid_inputs).toEqual({ root_count_limit: '2.5' });

  // Clearing the offending parameter unlocks YAML and saves without ever persisting `count_limit: 2`.
  await page.getByRole('button', { name: 'Clear count_limit' }).click();
  await expect(page.locator('[data-catalog-param="count_limit"]').getByRole('alert')).toHaveCount(0);
  await expect(page.getByRole('button', { name: 'YAML', exact: true })).toBeEnabled();
  await expect(page.getByText('Draft saved · revision 2')).toBeVisible();
  expect(exampleTelemetry.putConfigs.at(-1)).toEqual({ count: 4, size: 10 });
});

test('keeps sibling invalid input isolated when removing undeclared, fixed, or enum YAML object overrides', async ({ page }) => {
  async function exportLocalCopy() {
    await page.getByRole('button', { name: 'Export local copy' }).click();
    const dialog = page.getByRole('dialog', { name: 'Some edits may be missing from this copy.' });
    await expect(dialog).toBeVisible();
    const [download] = await Promise.all([
      page.waitForEvent('download'),
      dialog.getByRole('button', { name: 'Export anyway' }).click(),
    ]);
    return JSON.parse(await readFile(await download.path(), 'utf8'));
  }

  for (const [variant, actionName] of [
    ['undeclared', 'Remove count'],
    ['fixed', 'Remove count override'],
    ['enum', 'Reset count to default'],
  ] as const) {
    const variantSchema = {
      ...schema,
      config_schema: {
        $schema: 'https://json-schema.org/draft/2020-12/schema',
        type: 'object',
        title: 'Pipeline parameters',
        additionalProperties: variant === 'undeclared',
        properties: {
          count_limit: { type: 'integer', title: 'Count limit', minimum: 1 },
          ...(variant === 'enum' ? { count: { type: 'string', title: 'Count mode', enum: ['auto', 'fast'], default: 'auto' } } : {}),
        },
        'x-helixweave-parameters': [
          ...(variant === 'fixed' ? [{ name: 'count', group: 'Execution', status: 'fixed' }] : []),
          ...(variant === 'enum' ? [{ name: 'count', group: 'Execution', status: 'editable' }] : []),
          { name: 'count_limit', group: 'Execution', status: 'editable' },
        ],
      },
    };

    await page.unrouteAll({ behavior: 'ignoreErrors' });
    const telemetry = await setupCatalogDraft(page, { count_limit: 7 }, variantSchema);
    await page.goto(`/workflows/${workflow.workflow_id}/new-run`);
    await page.getByRole('button', { name: 'Workflow settings' }).click();

    await page.getByRole('button', { name: 'Split', exact: true }).click();
    const yamlEditor = page.locator('.hw-yaml-editor .cm-content');
    await expect(yamlEditor).toBeVisible();
    await yamlEditor.click();
    await page.keyboard.press('ControlOrMeta+a');
    await page.keyboard.insertText('count_limit: 7\ncount:\n  limit: 11\n');
    await page.getByRole('button', { name: 'Form', exact: true }).click();

    const limitInput = page.locator('#root_count_limit');
    await limitInput.click();
    await limitInput.press('ControlOrMeta+a');
    await page.keyboard.type('2.5');
    await limitInput.press('Tab');

    const limitRow = page.locator('[data-catalog-param="count_limit"]');
    await expect(limitRow).toContainText('Invalid input');
    await expect(limitRow.getByRole('alert')).toContainText('whole number');
    await expect(page.getByRole('button', { name: 'YAML', exact: true })).toBeDisabled();
    expect(telemetry.putCount).toBe(0);

    const beforeRemoveCopy = await exportLocalCopy();
    expect(beforeRemoveCopy.workbench.config.count_limit).toBe(7);
    expect(beforeRemoveCopy.invalid_inputs).toEqual({ root_count_limit: '2.5' });

    await page.getByRole('button', { name: actionName }).click();
    await expect(limitInput).toHaveValue('2.5');
    await expect(limitRow).toContainText('Invalid input');
    await expect(limitRow.getByRole('alert')).toContainText('whole number');
    await expect(page.getByRole('button', { name: 'YAML', exact: true })).toBeDisabled();
    await page.waitForTimeout(800);
    expect(telemetry.putCount).toBe(0);

    const afterRemoveCopy = await exportLocalCopy();
    expect(afterRemoveCopy.workbench.config).toEqual({ count_limit: 7 });
    expect(afterRemoveCopy.invalid_inputs).toEqual({ root_count_limit: '2.5' });

    // Only replacing the invalid field with a valid integer saves, and never writes intermediate 2.
    await limitInput.click();
    await limitInput.press('ControlOrMeta+a');
    await page.keyboard.type('12');
    await expect(page.getByText('Draft saved · revision 2')).toBeVisible();
    expect(telemetry.putCount).toBe(1);
    expect(telemetry.putConfigs.at(-1)).toEqual({ count_limit: 12 });
  }
});

test('isolates invalid inputs bidirectionally between nested properties and concatenated siblings', async ({ page }) => {
  async function exportLocalCopy() {
    await page.getByRole('button', { name: 'Export local copy' }).click();
    const dialog = page.getByRole('dialog', { name: 'Some edits may be missing from this copy.' });
    await expect(dialog).toBeVisible();
    const [download] = await Promise.all([
      page.waitForEvent('download'),
      dialog.getByRole('button', { name: 'Export anyway' }).click(),
    ]);
    return JSON.parse(await readFile(await download.path(), 'utf8'));
  }

  // 1. Nested enum count.limit + top-level integer count_limit -> Clear count keeps count_limit error.
  const nestedEnumSchema = {
    ...schema,
    config_schema: {
      $schema: 'https://json-schema.org/draft/2020-12/schema',
      type: 'object',
      title: 'Pipeline parameters',
      additionalProperties: false,
      properties: {
        count: {
          type: 'object',
          title: 'Count settings',
          properties: { limit: { type: 'string', title: 'Limit mode', enum: ['red', 'blue'] } },
        },
        count_limit: { type: 'integer', title: 'Count limit', minimum: 1 },
      },
      'x-helixweave-parameters': [
        { name: 'count', group: 'Execution', status: 'editable' },
        { name: 'count_limit', group: 'Execution', status: 'editable' },
      ],
    },
  };
  let telemetry = await setupCatalogDraft(page, { count: { limit: 'blue' }, count_limit: 7 }, nestedEnumSchema);
  await page.goto(`/workflows/${workflow.workflow_id}/new-run`);
  await page.getByRole('button', { name: 'Workflow settings' }).click();

  const flatRow1 = page.locator('[data-catalog-param="count_limit"]');
  const countRow1 = page.locator('[data-catalog-param="count"]');
  const flatInput1 = flatRow1.locator('input');
  await flatInput1.click();
  await flatInput1.press('ControlOrMeta+a');
  await page.keyboard.type('2.5');
  await flatInput1.press('Tab');
  await expect(flatRow1).toContainText('Invalid input');
  await expect(countRow1).not.toContainText('Invalid input');
  expect(telemetry.putCount).toBe(0);

  await page.getByRole('button', { name: 'Clear count', exact: true }).click();
  await expect(flatInput1).toHaveValue('2.5');
  await expect(flatRow1).toContainText('Invalid input');
  await expect(flatRow1.getByRole('alert')).toContainText('whole number');
  await expect(page.getByRole('button', { name: 'YAML', exact: true })).toBeDisabled();
  await page.waitForTimeout(800);
  expect(telemetry.putCount).toBe(0);
  const copy1 = await exportLocalCopy();
  expect(copy1.workbench.config).toEqual({ count_limit: 7 });
  expect(copy1.invalid_inputs).toEqual({ root_count_limit: '2.5' });

  await flatInput1.click();
  await flatInput1.press('ControlOrMeta+a');
  await page.keyboard.type('12');
  await expect(page.getByText('Draft saved · revision 2')).toBeVisible();
  expect(telemetry.putConfigs.at(-1)).toEqual({ count_limit: 12 });

  // 2. Swapped: nested integer count.limit + top-level enum count_limit -> Reset count_limit keeps count error.
  await page.unrouteAll({ behavior: 'ignoreErrors' });
  const nestedIntSchema = {
    ...schema,
    config_schema: {
      $schema: 'https://json-schema.org/draft/2020-12/schema',
      type: 'object',
      title: 'Pipeline parameters',
      additionalProperties: false,
      properties: {
        count: {
          type: 'object',
          title: 'Count settings',
          properties: { limit: { type: 'integer', title: 'Nested limit', minimum: 1 } },
        },
        count_limit: { type: 'string', title: 'Limit mode', enum: ['red', 'blue'], default: 'red' },
      },
      'x-helixweave-parameters': [
        { name: 'count', group: 'Execution', status: 'editable' },
        { name: 'count_limit', group: 'Execution', status: 'editable' },
      ],
    },
  };
  telemetry = await setupCatalogDraft(page, { count: { limit: 7 }, count_limit: 'blue' }, nestedIntSchema);
  await page.goto(`/workflows/${workflow.workflow_id}/new-run`);
  await page.getByRole('button', { name: 'Workflow settings' }).click();

  const countRow2 = page.locator('[data-catalog-param="count"]');
  const flatRow2 = page.locator('[data-catalog-param="count_limit"]');
  const nestedInput2 = countRow2.locator('input');
  await nestedInput2.click();
  await nestedInput2.press('ControlOrMeta+a');
  await page.keyboard.type('2.5');
  await nestedInput2.press('Tab');
  await expect(countRow2).toContainText('Invalid input');
  await expect(flatRow2).not.toContainText('Invalid input');
  expect(telemetry.putCount).toBe(0);

  await page.getByRole('button', { name: 'Reset count_limit to default', exact: true }).click();
  await expect(nestedInput2).toHaveValue('2.5');
  await expect(countRow2).toContainText('Invalid input');
  await expect(countRow2.getByRole('alert')).toContainText('whole number');
  await expect(flatRow2).toContainText('Using default');
  await expect(page.getByRole('button', { name: 'YAML', exact: true })).toBeDisabled();
  await page.waitForTimeout(800);
  expect(telemetry.putCount).toBe(0);
  const copy2 = await exportLocalCopy();
  expect(copy2.workbench.config).toEqual({ count: { limit: 7 } });
  expect(copy2.invalid_inputs).toEqual({ root_count: '2.5' });

  await nestedInput2.click();
  await nestedInput2.press('ControlOrMeta+a');
  await page.keyboard.type('12');
  await expect(page.getByText('Draft saved · revision 2')).toBeVisible();
  expect(telemetry.putConfigs.at(-1)).toEqual({ count: { limit: 12 } });

  // 3. Both nested integer count.limit and top-level integer count_limit -> row attribution isolates both.
  await page.unrouteAll({ behavior: 'ignoreErrors' });
  const bothIntSchema = {
    ...schema,
    config_schema: {
      $schema: 'https://json-schema.org/draft/2020-12/schema',
      type: 'object',
      title: 'Pipeline parameters',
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
  telemetry = await setupCatalogDraft(page, { count: { limit: 7 }, count_limit: 9 }, bothIntSchema);
  await page.goto(`/workflows/${workflow.workflow_id}/new-run`);
  await page.getByRole('button', { name: 'Workflow settings' }).click();

  const countRow3 = page.locator('[data-catalog-param="count"]');
  const flatRow3 = page.locator('[data-catalog-param="count_limit"]');
  const nestedInput3 = countRow3.locator('input');
  const flatInput3 = flatRow3.locator('input');
  await flatInput3.click();
  await flatInput3.press('ControlOrMeta+a');
  await page.keyboard.type('2.5');
  await flatInput3.press('Tab');
  await expect(flatRow3).toContainText('Invalid input');
  await expect(countRow3).not.toContainText('Invalid input');
  await expect(nestedInput3).toHaveValue('7');

  await page.getByRole('button', { name: 'Clear count', exact: true }).click();
  await expect(flatInput3).toHaveValue('2.5');
  await expect(flatRow3).toContainText('Invalid input');
  await expect(flatRow3.getByRole('alert')).toContainText('whole number');
  await expect(page.getByRole('button', { name: 'YAML', exact: true })).toBeDisabled();
  await page.waitForTimeout(800);
  expect(telemetry.putCount).toBe(0);
  const copy3 = await exportLocalCopy();
  expect(copy3.workbench.config).toEqual({ count_limit: 9 });
  expect(copy3.invalid_inputs).toEqual({ root_count_limit: '2.5' });

  await flatInput3.click();
  await flatInput3.press('ControlOrMeta+a');
  await page.keyboard.type('12');
  await expect(page.getByText('Draft saved · revision 2')).toBeVisible();
  expect(telemetry.putConfigs.at(-1)).toEqual({ count_limit: 12 });

  // 4. Simultaneous dual invalid inputs (both directions) preserve first error & block save until both clear.
  const bothIntDefaultSchema = {
    ...bothIntSchema,
    config_schema: {
      ...bothIntSchema.config_schema,
      properties: {
        ...bothIntSchema.config_schema.properties,
        count_limit: { type: 'integer', title: 'Count limit', minimum: 1, default: 5 },
      },
    },
  };
  await page.unrouteAll({ behavior: 'ignoreErrors' });
  telemetry = await setupCatalogDraft(page, { count: { limit: 7 }, count_limit: 9 }, bothIntDefaultSchema);
  await page.goto(`/workflows/${workflow.workflow_id}/new-run`);
  await page.getByRole('button', { name: 'Workflow settings' }).click();

  const cRowA = page.locator('[data-catalog-param="count"]');
  const fRowA = page.locator('[data-catalog-param="count_limit"]');
  const cInA = cRowA.locator('input');
  const fInA = fRowA.locator('input');
  await fInA.click();
  await fInA.press('ControlOrMeta+a');
  await page.keyboard.type('2.5');
  await fInA.press('Tab');
  await cInA.click();
  await cInA.press('ControlOrMeta+a');
  await page.keyboard.type('3.5');
  await cInA.press('Tab');
  await expect(fRowA).toContainText('Invalid input');
  await expect(cRowA).toContainText('Invalid input');
  expect(telemetry.putCount).toBe(0);

  await page.getByRole('button', { name: 'Clear count', exact: true }).click();
  await expect(fInA).toHaveValue('2.5');
  await expect(fRowA).toContainText('Invalid input');
  await expect(fRowA.getByRole('alert')).toContainText('whole number');
  await expect(cRowA).not.toContainText('Invalid input');
  await expect(page.getByRole('button', { name: 'YAML', exact: true })).toBeDisabled();
  await page.waitForTimeout(800);
  expect(telemetry.putCount).toBe(0);
  const dualCopyA = await exportLocalCopy();
  expect(dualCopyA.workbench.config).toEqual({ count_limit: 9 });
  expect(dualCopyA.invalid_inputs).toEqual({ root_count_limit: '2.5' });

  await fInA.click();
  await fInA.press('ControlOrMeta+a');
  await page.keyboard.type('12');
  await expect(page.getByText('Draft saved · revision 2')).toBeVisible();
  expect(telemetry.putConfigs.at(-1)).toEqual({ count_limit: 12 });

  // Reverse order: nested 3.5 first, top-level 2.5 second -> Reset count_limit & typing valid 3 still keep nested 3.5.
  await page.unrouteAll({ behavior: 'ignoreErrors' });
  telemetry = await setupCatalogDraft(page, { count: { limit: 7 }, count_limit: 9 }, bothIntDefaultSchema);
  await page.goto(`/workflows/${workflow.workflow_id}/new-run`);
  await page.getByRole('button', { name: 'Workflow settings' }).click();

  const cRowB = page.locator('[data-catalog-param="count"]');
  const fRowB = page.locator('[data-catalog-param="count_limit"]');
  const cInB = cRowB.locator('input');
  const fInB = fRowB.locator('input');
  await cInB.click();
  await cInB.press('ControlOrMeta+a');
  await page.keyboard.type('3.5');
  await cInB.press('Tab');
  await fInB.click();
  await fInB.press('ControlOrMeta+a');
  await page.keyboard.type('2.5');
  await fInB.press('Tab');
  await expect(cRowB).toContainText('Invalid input');
  await expect(fRowB).toContainText('Invalid input');

  await page.getByRole('button', { name: 'Reset count_limit to default', exact: true }).click();
  await expect(cInB).toHaveValue('3.5');
  await expect(cRowB).toContainText('Invalid input');
  await expect(cRowB.getByRole('alert')).toContainText('whole number');
  await expect(fRowB).toContainText('Using default');
  await page.waitForTimeout(800);
  expect(telemetry.putCount).toBe(0);

  // Typing a valid 3 into top-level count_limit while nested count.limit still has 3.5 also must NOT save.
  await fInB.click();
  await page.keyboard.type('3');
  await fInB.press('Tab');
  await expect(cInB).toHaveValue('3.5');
  await expect(cRowB).toContainText('Invalid input');
  await expect(page.getByRole('button', { name: 'YAML', exact: true })).toBeDisabled();
  await page.waitForTimeout(800);
  expect(telemetry.putCount).toBe(0);
  const dualCopyB = await exportLocalCopy();
  expect(dualCopyB.workbench.config).toEqual({ count: { limit: 7 }, count_limit: 3 });
  expect(dualCopyB.invalid_inputs).toEqual({ root_count: '3.5' });

  await cInB.click();
  await cInB.press('ControlOrMeta+a');
  await page.keyboard.type('12');
  await expect(page.getByText('Draft saved · revision 2')).toBeVisible();
  expect(telemetry.putConfigs.at(-1)).toEqual({ count: { limit: 12 }, count_limit: 3 });
});

test('warns before exporting local copy when an invalid sibling input is present and preserves valid nested edits', async ({ page }, testInfo) => {
  const bothIntSchema = {
    ...schema,
    config_schema: {
      $schema: 'https://json-schema.org/draft/2020-12/schema',
      type: 'object',
      title: 'Pipeline parameters',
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
  const telemetry = await setupCatalogDraft(page, { count: { limit: 7 }, count_limit: 9 }, bothIntSchema);
  await page.setViewportSize({ width: 1440, height: 900 });
  await page.goto(`/workflows/${workflow.workflow_id}/new-run`);
  await page.getByRole('button', { name: 'Workflow settings' }).click();

  const countRow = page.locator('[data-catalog-param="count"]');
  const flatRow = page.locator('[data-catalog-param="count_limit"]');
  const nestedInput = countRow.locator('input');
  const flatInput = flatRow.locator('input');

  // Change saved count.limit from 7 -> 8, then enter invalid 3.5 into sibling count_limit.
  await nestedInput.click();
  await nestedInput.press('ControlOrMeta+a');
  await page.keyboard.type('8');
  await flatInput.click();
  await flatInput.press('ControlOrMeta+a');
  await page.keyboard.type('3.5');
  await flatInput.press('Tab');
  await page.waitForTimeout(800);
  expect(telemetry.putCount).toBe(0);

  await expect(page.getByLabel('Changed settings')).toContainText('Count settings = {"limit":8}');
  await expect(page.getByLabel('Changed settings')).toContainText('Count limit = Invalid input (not saved)');
  await expect(page.getByRole('button', { name: 'Export JSON' })).toBeDisabled();

  // Clicking Export local copy opens a lightweight warning instead of silently omitting/reverting edits.
  await page.getByRole('button', { name: 'Export local copy' }).click();
  const dialog = page.getByRole('dialog', { name: 'Some edits may be missing from this copy.' });
  await expect(dialog).toBeVisible();
  await expect(dialog).toContainText('Count limit (count_limit)');
  await expect(dialog).toContainText('"3.5"');
  await expect(dialog).toContainText('keeps the last saved value (9)');
  await page.screenshot({ path: testInfo.outputPath('export-warning-missing-edits.png'), fullPage: false });

  // Export anyway preserves count.limit=8 (never 7) alongside saved count_limit=9 and raw invalid input.
  const [warnedDownload] = await Promise.all([
    page.waitForEvent('download'),
    dialog.getByRole('button', { name: 'Export anyway' }).click(),
  ]);
  const warnedCopy = JSON.parse(await readFile(await warnedDownload.path(), 'utf8'));
  expect(warnedCopy.workbench.config).toEqual({ count: { limit: 8 }, count_limit: 9 });
  expect(warnedCopy.invalid_inputs).toEqual({ root_count_limit: '3.5' });

  // Review setting focuses the offending input directly while keeping current edits intact.
  await page.getByRole('button', { name: 'Workflow settings' }).click();
  await page.getByRole('button', { name: 'Export local copy' }).click();
  await page.getByRole('dialog', { name: 'Some edits may be missing from this copy.' })
    .getByRole('button', { name: 'Review setting' }).click();
  await expect(flatInput).toBeFocused();
  await expect(nestedInput).toHaveValue('8');
  await expect(flatInput).toHaveValue('3.5');

  // Fix count_limit to 12, save, verify direct error-free export and persistence on reload.
  await flatInput.press('ControlOrMeta+a');
  await page.keyboard.type('12');
  await expect(page.getByText('Draft saved · revision 2')).toBeVisible();
  expect(telemetry.putConfigs.at(-1)).toEqual({ count: { limit: 8 }, count_limit: 12 });

  const [cleanDownload] = await Promise.all([
    page.waitForEvent('download'),
    page.getByRole('button', { name: 'Export local copy' }).click(),
  ]);
  await expect(page.getByRole('dialog')).toHaveCount(0);
  const cleanCopy = JSON.parse(await readFile(await cleanDownload.path(), 'utf8'));
  expect(cleanCopy.workbench.config).toEqual({ count: { limit: 8 }, count_limit: 12 });
  expect(cleanCopy.invalid_inputs).toBeUndefined();

  await page.reload();
  await page.getByRole('button', { name: 'Workflow settings' }).click();
  await expect(page.locator('[data-catalog-param="count"] input')).toHaveValue('8');
  await expect(page.locator('[data-catalog-param="count_limit"] input')).toHaveValue('12');
});

test('isolates same-group nested and underscore siblings, non-catalog schemas, and execution options on export and focus', async ({ page }) => {
  // 1. Single catalog item `tuning` containing both `count.limit` and `count_limit`.
  const singleGroupSchema = {
    ...schema,
    config_schema: {
      $schema: 'https://json-schema.org/draft/2020-12/schema',
      type: 'object',
      title: 'Pipeline parameters',
      additionalProperties: false,
      properties: {
        tuning: {
          type: 'object',
          title: 'Tuning',
          properties: {
            count: {
              type: 'object',
              title: 'Count settings',
              properties: { limit: { type: 'integer', title: 'Nested limit', minimum: 1 } },
            },
            count_limit: { type: 'integer', title: 'Count limit', minimum: 1 },
          },
        },
      },
      'x-helixweave-parameters': [
        { name: 'tuning', group: 'Execution', status: 'editable' },
      ],
    },
    option_schema: {
      $schema: 'https://json-schema.org/draft/2020-12/schema',
      type: 'object',
      properties: {
        capacity: { type: 'integer', title: 'Capacity' },
        levels: { type: 'array', items: { type: 'integer' } },
      },
      additionalProperties: false,
    },
  };
  const telemetry = await setupCatalogDraft(page, { tuning: { count: { limit: 7 }, count_limit: 9 } }, singleGroupSchema);
  await page.goto(`/workflows/${workflow.workflow_id}/new-run`);
  await page.getByRole('button', { name: 'Workflow settings' }).click();

  const nestedInGroup = page.locator('[data-field-path=\'["tuning","count","limit"]\'] input');
  const flatInGroup = page.locator('[data-field-path=\'["tuning","count_limit"]\'] input');

  // Forward direction: edit tuning.count.limit 7 -> 8, immediately type 3.5 key-by-key into tuning.count_limit.
  await nestedInGroup.click();
  await nestedInGroup.press('ControlOrMeta+a');
  await page.keyboard.type('8');
  await flatInGroup.click();
  await flatInGroup.press('ControlOrMeta+a');
  await page.keyboard.type('3.5');
  await flatInGroup.press('Tab');
  await page.waitForTimeout(800);
  expect(telemetry.putCount).toBe(0);

  await expect(nestedInGroup).toHaveValue('8');
  await expect(page.locator('[data-field-path=\'["tuning","count","limit"]\']')).not.toContainText('Invalid');
  await page.getByRole('button', { name: 'Export local copy' }).click();
  let dialog = page.getByRole('dialog', { name: 'Some edits may be missing from this copy.' });
  await expect(dialog).toContainText('Count limit (tuning.count_limit)');
  await expect(dialog).not.toContainText('tuning.count.limit');
  await expect(dialog).toContainText('keeps the last saved value (9)');

  const [groupForwardDownload] = await Promise.all([
    page.waitForEvent('download'),
    dialog.getByRole('button', { name: 'Export anyway' }).click(),
  ]);
  const forwardCopy = JSON.parse(await readFile(await groupForwardDownload.path(), 'utf8'));
  expect(forwardCopy.workbench.config).toEqual({ tuning: { count: { limit: 8 }, count_limit: 9 } });
  expect(forwardCopy.invalid_inputs).toEqual({ root_tuning_count_limit: '3.5' });

  // Continue editing tuning.count.limit from 8 -> 10 while tuning.count_limit still holds 3.5:
  // must NOT truncate tuning.count_limit to 3 or auto-save, and second export must yield 10/9 + "3.5".
  await nestedInGroup.click();
  await nestedInGroup.press('ControlOrMeta+a');
  await page.keyboard.type('10');
  await page.waitForTimeout(1200);
  expect(telemetry.putCount).toBe(0);
  await expect(flatInGroup).toHaveValue('3.5');
  await expect(page.locator('[data-field-path=\'["tuning","count_limit"]\']')).toContainText('whole number');

  await page.getByRole('button', { name: 'Export local copy' }).click();
  dialog = page.getByRole('dialog', { name: 'Some edits may be missing from this copy.' });
  await expect(dialog).toContainText('Count limit (tuning.count_limit)');
  const [groupSecondDownload] = await Promise.all([
    page.waitForEvent('download'),
    dialog.getByRole('button', { name: 'Export anyway' }).click(),
  ]);
  const secondCopy = JSON.parse(await readFile(await groupSecondDownload.path(), 'utf8'));
  expect(secondCopy.workbench.config).toEqual({ tuning: { count: { limit: 10 }, count_limit: 9 } });
  expect(secondCopy.invalid_inputs).toEqual({ root_tuning_count_limit: '3.5' });

  await page.getByRole('button', { name: 'Export local copy' }).click();
  await page.getByRole('dialog', { name: 'Some edits may be missing from this copy.' })
    .getByRole('button', { name: 'Review setting' }).click();
  await expect(flatInGroup).toBeFocused();

  // Fix tuning.count_limit to 12, save, then test reverse direction: edit tuning.count_limit -> 5, type 3.5 into tuning.count.limit.
  await flatInGroup.press('ControlOrMeta+a');
  await page.keyboard.type('12');
  await expect(page.getByText('Draft saved · revision 2')).toBeVisible();
  await flatInGroup.click();
  await flatInGroup.press('ControlOrMeta+a');
  await page.keyboard.type('5');
  await nestedInGroup.click();
  await nestedInGroup.press('ControlOrMeta+a');
  await page.keyboard.type('3.5');
  await nestedInGroup.press('Tab');
  await page.waitForTimeout(800);

  await page.getByRole('button', { name: 'Export local copy' }).click();
  dialog = page.getByRole('dialog', { name: 'Some edits may be missing from this copy.' });
  await expect(dialog).toContainText('Nested limit (tuning.count.limit)');
  await expect(dialog).toContainText('keeps the last saved value (10)');
  const [groupReverseDownload] = await Promise.all([
    page.waitForEvent('download'),
    dialog.getByRole('button', { name: 'Export anyway' }).click(),
  ]);
  const reverseCopy = JSON.parse(await readFile(await groupReverseDownload.path(), 'utf8'));
  expect(reverseCopy.workbench.config).toEqual({ tuning: { count: { limit: 10 }, count_limit: 5 } });
  await page.getByRole('button', { name: 'Export local copy' }).click();
  await page.getByRole('dialog', { name: 'Some edits may be missing from this copy.' })
    .getByRole('button', { name: 'Review setting' }).click();
  await expect(nestedInGroup).toBeFocused();

  // Fix nested back to 8, test execution option capacity focus when settings panel was collapsed.
  await nestedInGroup.press('ControlOrMeta+a');
  await page.keyboard.type('8');
  await expect(page.getByText('Draft saved · revision 3')).toBeVisible();
  const capacityInput = page.locator('[data-field-path=\'["capacity"]\'] input');
  await capacityInput.click();
  await page.keyboard.type('3.5');
  await capacityInput.press('Tab');
  await page.getByRole('button', { name: 'Workflow settings' }).click();
  await page.getByRole('button', { name: 'Export local copy' }).click();
  dialog = page.getByRole('dialog', { name: 'Some edits may be missing from this copy.' });
  await expect(dialog).toContainText('Capacity (capacity)');
  await dialog.getByRole('button', { name: 'Review setting' }).click();
  await expect(capacityInput).toBeFocused();

  // 2. Non-catalog schema (no x-helixweave-parameters) preserves count.limit=8 while count_limit is 3.5.
  await page.unrouteAll({ behavior: 'ignoreErrors' });
  const nonCatalogSchema = {
    ...schema,
    config_schema: {
      $schema: 'https://json-schema.org/draft/2020-12/schema',
      type: 'object',
      title: 'Pipeline parameters',
      additionalProperties: false,
      properties: {
        count: {
          type: 'object',
          title: 'Count settings',
          properties: { limit: { type: 'integer', title: 'Nested limit', minimum: 1 } },
        },
        count_limit: { type: 'integer', title: 'Count limit', minimum: 1 },
      },
    },
  };
  const plainTelemetry = await setupCatalogDraft(page, { count: { limit: 7 }, count_limit: 9 }, nonCatalogSchema);
  await page.goto(`/workflows/${workflow.workflow_id}/new-run`);
  await page.getByRole('button', { name: 'Workflow settings' }).click();
  const plainNested = page.locator('[data-field-path=\'["count","limit"]\'] input');
  const plainFlat = page.locator('[data-field-path=\'["count_limit"]\'] input');
  await plainNested.click();
  await plainNested.press('ControlOrMeta+a');
  await page.keyboard.type('8');
  await plainFlat.click();
  await plainFlat.press('ControlOrMeta+a');
  await page.keyboard.type('3.5');
  await plainFlat.press('Tab');
  await page.getByRole('button', { name: 'Export local copy' }).click();
  dialog = page.getByRole('dialog', { name: 'Some edits may be missing from this copy.' });
  await expect(dialog).toContainText('Count limit (count_limit)');
  const [plainDownload] = await Promise.all([
    page.waitForEvent('download'),
    dialog.getByRole('button', { name: 'Export anyway' }).click(),
  ]);
  const plainCopy = JSON.parse(await readFile(await plainDownload.path(), 'utf8'));
  expect(plainCopy.workbench.config).toEqual({ count: { limit: 8 }, count_limit: 9 });

  // Continue editing plainNested 8 -> 10 while plainFlat still holds 3.5: must stay invalid with zero PUTs and export 10/9.
  await plainNested.click();
  await plainNested.press('ControlOrMeta+a');
  await page.keyboard.type('10');
  await page.waitForTimeout(1200);
  expect(plainTelemetry.putCount).toBe(0);
  await expect(plainFlat).toHaveValue('3.5');
  await page.getByRole('button', { name: 'Export local copy' }).click();
  dialog = page.getByRole('dialog', { name: 'Some edits may be missing from this copy.' });
  await expect(dialog).toContainText('Count limit (count_limit)');
  const [plainSecondDownload] = await Promise.all([
    page.waitForEvent('download'),
    dialog.getByRole('button', { name: 'Export anyway' }).click(),
  ]);
  const plainSecondCopy = JSON.parse(await readFile(await plainSecondDownload.path(), 'utf8'));
  expect(plainSecondCopy.workbench.config).toEqual({ count: { limit: 10 }, count_limit: 9 });
  expect(plainSecondCopy.invalid_inputs).toEqual({ root_count_limit: '3.5' });

  await page.getByRole('button', { name: 'Export local copy' }).click();
  await page.getByRole('dialog', { name: 'Some edits may be missing from this copy.' })
    .getByRole('button', { name: 'Review setting' }).click();
  await expect(plainFlat).toBeFocused();
});
