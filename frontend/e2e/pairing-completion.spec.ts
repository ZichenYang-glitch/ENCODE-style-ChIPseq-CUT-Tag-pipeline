import { mkdirSync } from 'node:fs';
import { join } from 'node:path';
import { expect, type Page, test } from '@playwright/test';

const captureDir = process.env.PAIRING_CAPTURE_DIR;
const contractSha = 'b'.repeat(64);
const digestSha = 'c'.repeat(64);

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
  workflow_id: 'synth-bulk-like',
  name: 'Synthetic Bulk-like RNA-seq',
  version: '1.0.0',
  upstream: 'Synthetic Upstream 1.0',
  engine: 'nextflow',
  tier: 1,
  ready: true,
  offline_ready: true,
  reference_ready: true,
  hooks: [],
  draft: null,
  readiness_reasons: [],
};

function makeBulkLikeSchema(strandednessEnum: string[], referenceDefault?: string) {
  return {
    schema_version: '1.0.0',
    schema_dialect: 'https://json-schema.org/draft/2020-12/schema',
    contract_sha256: contractSha,
    coverage: { config: 'projected', samples: 'projected', options: 'projected' },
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
      additionalProperties: false,
      properties: {
        min_trimmed_reads: { type: 'integer', minimum: 1, default: 10000 },
      },
    },
    option_schema: {
      $schema: 'https://json-schema.org/draft/2020-12/schema',
      type: 'object',
      additionalProperties: false,
      properties: {},
    },
    sample_schema: {
      $schema: 'https://json-schema.org/draft/2020-12/schema',
      type: 'array',
      minItems: 1,
      items: {
        type: 'object',
        additionalProperties: false,
        required: ['sample_id', 'fastq_1', 'strandedness', 'library_id', 'lane_id', 'layout', 'reference_id'],
        properties: {
          sample_id: { type: 'string', pattern: '^[A-Za-z0-9_. -]{1,255}$' },
          fastq_1: { type: 'string', minLength: 1, pattern: '^([\\S\\s]*\\/)?[^\\s\\/]+\\.f(ast)?q(\\.gz)?$' },
          fastq_2: {
            type: 'string',
            anyOf: [
              { type: 'string', minLength: 1, pattern: '^([\\S\\s]*\\/)?[^\\s\\/]+\\.f(ast)?q(\\.gz)?$' },
              { const: '' },
            ],
          },
          strandedness: { type: 'string', enum: strandednessEnum },
          library_id: { type: 'string', pattern: '^[A-Za-z0-9][A-Za-z0-9_.-]{0,127}$' },
          lane_id: { type: 'string', pattern: '^[A-Za-z0-9][A-Za-z0-9_.-]{0,127}$' },
          layout: { type: 'string', enum: ['SE', 'PE'] },
          reference_id: {
            type: 'string',
            pattern: '^[A-Za-z0-9][A-Za-z0-9_.-]{0,127}$',
            ...(referenceDefault ? { default: referenceDefault } : {}),
          },
        },
      },
    },
  };
}

async function setupBulkMock(page: Page, options: {
  strandednessEnum: string[];
  profiles: Array<{ reference_profile_revision_id: string; name: string; ready: boolean }>;
  referenceDefault?: string;
  referenceGate?: Promise<void>;
  fileCount?: number;
  conflict?: boolean;
}) {
  let draft = {
    schema_version: 'intake-draft-workbench-v1',
    draft_id: 'draft-synth-1',
    workflow_id: workflow.workflow_id,
    pack_id: workflow.workflow_id,
    revision: 0,
    contract_sha256: contractSha,
    updated_at: '2026-12-18T10:00:00Z',
    config: { min_trimmed_reads: 10000 },
    options: {},
    yaml_text: 'min_trimmed_reads: 10000\n',
    reference_profile_revision_id: null as string | null,
    sample_rows: [] as Array<{ row_id: string; cells: Record<string, string> }>,
    intake: {} as Record<string, unknown>,
    pairing_confirmation: null as Record<string, unknown> | null,
  };

  const telemetry = { putCount: 0, createCount: 0, scanCount: 0, refCount: 0, putBodies: [] as unknown[] };
  const schema = makeBulkLikeSchema(options.strandednessEnum, options.referenceDefault);
  const files = Array.from({ length: options.fileCount ?? 0 }, (_, i) => ({
    file_ref: 'ref-' + i, display_path: 'batch/S' + i + '.tsv', size_bytes: 2048, mtime: '2026-12-18T09:00:00Z',
  }));
  if (files.length) {
    Object.assign(schema.sample_schema, {
      'x-helixweave-path-columns': ['input_file'],
      items: {
        type: 'object', additionalProperties: false, required: ['sample', 'input_file'],
        properties: { sample: { type: 'string' }, input_file: { type: 'string', minLength: 1 } },
      },
    });
  }
  const confirmation = {
    scan_id: 'scan-synth-1',
    pairing_proposal_id: 'prop-synth-1',
    confirmed_at: '2026-12-18T10:01:00Z',
    proposal_digest: digestSha,
  };
  const bindings = files.length
    ? files.map(file => ({ id: file.file_ref, kind: 'local', relative_path: file.display_path }))
    : [
      { id: 'file-r1', kind: 'local', relative_path: 'batch-01/SYNTH1_R1.fastq.gz' },
      { id: 'file-r2', kind: 'local', relative_path: 'batch-01/lane/SYNTH1_R2.fastq.gz' },
    ];

  await page.route('**/api/v1/**', async (route) => {
    const request = route.request();
    const url = new URL(request.url());
    const path = url.pathname;
    const method = request.method();
    const json = (body: unknown, status = 200) => route.fulfill({ status, contentType: 'application/json', body: JSON.stringify(body) });

    if (path === '/api/v1/auth/session') {
      return json({ ok: true, setup_required: false, authenticated: true, principal: { user_id: 'u1', username: 'researcher', role: 'member' } });
    }
    if (path === '/api/v1/viewer-config') return json({ viewer_url: '/viewer.html', agent_slots: [] });
    if (path === '/api/v1/workflows/') return json({ workflows: [workflow], environment });
    if (path === `/api/v1/workflows/${workflow.workflow_id}`) return json({ workflow, environment });
    if (path === `/api/v1/workflows/${workflow.workflow_id}/schema`) return json(schema);
    if (path === `/api/v1/workflows/${workflow.workflow_id}/reference-profiles`) {
      telemetry.refCount += 1;
      if (options.referenceGate) await options.referenceGate;
      return json({ profiles: options.profiles, next_cursor: null, complete: true });
    }
    if (path === `/api/v1/workflows/${workflow.workflow_id}/intake-draft` && method === 'GET') {
      return json(draft);
    }
    if (path === `/api/v1/workflows/${workflow.workflow_id}/intake-draft` && method === 'PUT') {
      telemetry.putCount += 1;
      const body = request.postDataJSON();
      telemetry.putBodies.push(body);
      if (Array.isArray(body.commands)) {
        const applyCmd = body.commands.find((c: { type: string }) => c.type === 'apply_pairing');
        if (applyCmd) {
          draft = {
            ...draft,
            revision: draft.revision + 1,
            sample_rows: files.length ? files.map((file, i) => ({
              row_id: 'row-' + i, cells: { sample: 'S' + i, input_file: file.file_ref },
            })) : [{
              row_id: `scan-${applyCmd.pairing_proposal_id}-0`,
              cells: { sample_id: 'SYNTH1', fastq_1: 'file-r1', fastq_2: 'file-r2', layout: 'PE' },
            }],
            intake: { bindings },
            pairing_confirmation: confirmation,
            updated_at: '2026-12-18T10:01:00Z',
          };
        }
      } else {
        // Mirror Go draft.go samePair: keep pairing_confirmation on initial fill of empty library_id/lane_id.
        const preserved = draft.pairing_confirmation && draft.sample_rows.every((before, idx) => {
          const after = body.sample_rows[idx];
          if (!after || before.row_id !== after.row_id) return false;
          for (const key of ['sample', 'sample_id', 'library_id', 'lane_id', 'layout', 'fastq_1', 'fastq_2']) {
            if (((before.cells[key] ?? '') !== '' || key === 'fastq_1' || key === 'fastq_2') &&
              (before.cells[key] ?? '') !== (after.cells[key] ?? '')) {
              return false;
            }
          }
          return true;
        });
        draft = {
          ...draft,
          config: body.config,
          options: body.options,
          sample_rows: body.sample_rows,
          yaml_text: body.yaml_text ?? draft.yaml_text,
          pairing_confirmation: preserved ? draft.pairing_confirmation : null,
          revision: draft.revision + 1,
          updated_at: '2026-12-18T10:01:05Z',
        };
      }
      return json(draft);
    }
    if (path === '/api/v1/intake-scans' && method === 'GET') {
      return json({ roots: [{ root_id: 'intake', display_name: 'Lab FASTQ Root' }] });
    }
    if (path === '/api/v1/intake-scans' && method === 'POST') {
      telemetry.scanCount += 1;
      const body = request.postDataJSON();
      if (files.length) {
        const start = Number(body.cursor ?? 0);
        const batch = files.slice(start, start + 100);
        const next_cursor = start + 100 < files.length ? String(start + 100) : null;
        const proposal = {
          schema_version: 'pairing-proposal-v1', proposal_id: confirmation.pairing_proposal_id,
          scan_id: confirmation.scan_id, draft_id: draft.draft_id, base_revision: draft.revision,
          contract_sha256: contractSha, proposal_digest: digestSha,
          created_at: '2026-12-18T10:00:00Z', expires_at: '2026-12-18T10:05:00Z',
          entries: batch.map((file, i) => ({
            operation: 'add', row_id: null, cells: { sample: 'S' + (start + i), input_file: file.file_ref },
          })),
          issues: options.conflict && !next_cursor ? [{
            severity: 'error', code: 'AMBIGUOUS_SAMPLE_FILE', message: 'Ambiguous',
            path: 'second/same.tsv', hint: 'first/same.tsv',
          }] : [],
        };
        return json({
          scan_id: confirmation.scan_id, next_cursor, files: batch,
          ...(files.length <= 100 ? { pairing_proposal: proposal } : {
            pairing_proposal: null, pairing_page: proposal, total_entries: files.length, total_issues: Number(!!options.conflict),
          }),
        });
      }
      return json({
        scan_id: 'scan-synth-1',
        next_cursor: null,
        files: [
          { file_ref: 'file-r1', display_path: `${body.prefix ?? 'batch-01'}/SYNTH1_R1.fastq.gz`, size_bytes: 2048, mtime: '2026-12-18T09:00:00Z' },
          { file_ref: 'file-r2', display_path: `${body.prefix ?? 'batch-01'}/lane/SYNTH1_R2.fastq.gz`, size_bytes: 2048, mtime: '2026-12-18T09:00:00Z' },
        ],
        pairing_proposal: {
          schema_version: 'pairing-proposal-v1',
          proposal_id: 'prop-synth-1',
          scan_id: 'scan-synth-1',
          draft_id: draft.draft_id,
          base_revision: draft.revision,
          contract_sha256: contractSha,
          entries: [{
            operation: 'add',
            row_id: null,
            cells: { sample_id: 'SYNTH1', fastq_1: 'file-r1', fastq_2: 'file-r2', layout: 'PE' },
          }],
          issues: [],
          created_at: '2026-12-18T10:00:00Z',
          expires_at: '2026-12-18T10:05:00Z',
          proposal_digest: digestSha,
        },
      });
    }
    if (path === `/api/v1/workflows/${workflow.workflow_id}/runs` && method === 'POST') {
      telemetry.createCount += 1;
      return json({ run: { run_id: 'unexpected' } });
    }
    return json({ ok: false, issues: [{ code: 'UNEXPECTED_E2E_REQUEST', message: `${method} ${path}`, severity: 'error' }] }, 404);
  });

  return { telemetry, readDraft: () => draft };
}

async function capture(page: Page, filename: string) {
  if (!captureDir) return;
  mkdirSync(captureDir, { recursive: true });
  await page.screenshot({ path: join(captureDir, filename), fullPage: true });
}

async function expectNoOverflow(page: Page) {
  const overflow = await page.evaluate(() => document.documentElement.scrollWidth - document.documentElement.clientWidth);
  expect(overflow).toBeLessThanOrEqual(0);
}

test('single-row paired sample gets editable grounded completions, preserves pairing on save and reopen, and creates zero runs', async ({ page }) => {
  const { telemetry, readDraft } = await setupBulkMock(page, {
    strandednessEnum: ['forward', 'reverse', 'unstranded', 'auto'],
    profiles: [
      { reference_profile_revision_id: 'GRCh38-synth-v1', name: 'Synthetic GRCh38', ready: true },
      { reference_profile_revision_id: 'GRCh38-pending', name: 'Unready GRCh38', ready: false },
    ],
  });

  await page.goto(`/workflows/${workflow.workflow_id}/new-run`);
  await expect(page.getByRole('heading', { name: 'Input draft' })).toBeVisible();

  await page.getByRole('button', { name: 'Scan files & confirm pairs' }).click();
  await page.getByLabel('Controlled intake root').selectOption('intake');
  await page.getByLabel('Subfolder (optional)').fill('batch-01');
  await page.getByRole('button', { name: 'Scan & Propose Pairs' }).click();

  const suggestions = page.getByRole('region', { name: 'Suggested draft completions' });
  await expect(suggestions).toBeVisible();
  const pair = page.getByRole('listitem').filter({ hasText: 'Different folders' });
  await expect(pair).toContainText('fastq_1=batch-01/SYNTH1_R1.fastq.gz');
  await expect(pair).toContainText('fastq_2=batch-01/lane/SYNTH1_R2.fastq.gz');
  await expect(suggestions.getByLabel(/^library_id/)).toHaveValue('local-lib-1');
  await expect(suggestions.getByLabel(/^lane_id/)).toHaveValue('local-lane-1');
  await expect(suggestions.getByLabel(/^reference_id/)).toHaveValue('GRCh38-synth-v1');
  await expect(suggestions.getByLabel(/^strandedness/)).toHaveValue('auto');
  await expect(suggestions).toContainText('Local ID · editable');
  await expect(suggestions).toContainText('Single available reference');
  await expectNoOverflow(page);
  await capture(page, '01-single-row-completion-preview.png');

  // Override one suggested field before confirming.
  await suggestions.getByLabel(/^library_id/).fill('synth-lib-01');
  await page.getByRole('button', { name: 'Apply Confirmed Pairs' }).click();

  await expect(page.getByText('Draft saved · revision 2')).toBeVisible();
  await expect(page.getByText(/Pairing confirmed/)).toBeVisible();
  await expect(page.getByRole('region', { name: 'Input issues' })).toHaveCount(0);
  await expect(page.getByLabel('Sample SYNTH1 library_id')).toHaveValue('synth-lib-01');
  await expect(page.getByLabel('Sample SYNTH1 lane_id')).toHaveValue('local-lane-1');
  await expect(page.getByLabel('Sample SYNTH1 reference_id')).toHaveValue('GRCh38-synth-v1');
  await expect(page.getByLabel('Sample SYNTH1 strandedness')).toHaveValue('auto');
  await expectNoOverflow(page);
  await capture(page, '02-single-row-saved-zero-errors.png');

  // Verify narrow mobile viewport (390x844) without horizontal overflow.
  await page.setViewportSize({ width: 390, height: 844 });
  await expectNoOverflow(page);
  await capture(page, '03-single-row-narrow-390.png');
  await page.setViewportSize({ width: 1440, height: 900 });

  // Reopen the page and confirm explicit values, pairing confirmation, and zero runs.
  await page.reload();
  await expect(page.getByText('Draft saved · revision 2')).toBeVisible();
  await expect(page.getByText(/Pairing confirmed/)).toBeVisible();
  await expect(page.getByLabel('Sample SYNTH1 library_id')).toHaveValue('synth-lib-01');
  await expect(page.getByLabel('Sample SYNTH1 lane_id')).toHaveValue('local-lane-1');
  await expect(page.getByLabel('Sample SYNTH1 reference_id')).toHaveValue('GRCh38-synth-v1');
  await expect(page.getByLabel('Sample SYNTH1 strandedness')).toHaveValue('auto');
  expect(telemetry.scanCount).toBe(1);
  expect(telemetry.putCount).toBe(2);
  expect(telemetry.createCount).toBe(0);
  expect(readDraft().pairing_confirmation).not.toBeNull();
});

test('control path leaves ambiguous reference and non-auto strandedness explicit and tucks technical regex in details', async ({ page }) => {
  const { telemetry } = await setupBulkMock(page, {
    strandednessEnum: ['forward', 'reverse', 'unstranded'],
    profiles: [
      { reference_profile_revision_id: 'GRCh38-v1', name: 'Human GRCh38', ready: true },
      { reference_profile_revision_id: 'GRCm39-v1', name: 'Mouse GRCm39', ready: true },
    ],
  });

  await page.goto(`/workflows/${workflow.workflow_id}/new-run`);
  await page.getByRole('button', { name: 'Scan files & confirm pairs' }).click();
  await page.getByLabel('Controlled intake root').selectOption('intake');
  await page.getByRole('button', { name: 'Scan & Propose Pairs' }).click();

  const suggestions = page.getByRole('region', { name: 'Suggested draft completions' });
  await expect(suggestions).toBeVisible();
  await expect(suggestions.getByLabel(/^strandedness/)).toHaveValue('');
  await expect(suggestions.getByLabel(/^reference_id/)).toHaveValue('');
  await expect(suggestions).toContainText('2 compatible ready references are available');
  await expect(suggestions).toContainText('No default or auto option is declared');

  // Skip local IDs as well to observe all four required empty-field prompts in the sample table.
  await page.getByRole('button', { name: 'Skip all suggestions' }).click();
  await page.getByRole('button', { name: 'Apply Confirmed Pairs' }).click();

  const issues = page.getByRole('region', { name: 'Input issues' });
  await expect(issues).toBeVisible();
  await expect(issues).toContainText('Record 1 · library_id is required.');
  await expect(issues).toContainText('Record 1 · lane_id is required.');
  await expect(issues).toContainText('Record 1 · reference_id is required.');
  await expect(issues).toContainText('Record 1 · strandedness is required.');
  await expect(issues).not.toContainText('must match pattern');
  const libraryIssue = issues.locator('li', { hasText: 'samples[0].library_id' });
  await expect(libraryIssue.locator('details')).not.toHaveAttribute('open', '');
  await capture(page, '04-cannot-auto-decide-control.png');

  // Expand Technical details on a pattern-constrained field to confirm the regex remains accessible on demand.
  await libraryIssue.getByText('Technical details').click();
  await expect(libraryIssue.locator('details[open] code')).toContainText('Pattern: ^[A-Za-z0-9]');

  // Focus strandedness and choose an explicit option via active-cell quick-select.
  await page.getByRole('button', { name: 'Focus samples[0].strandedness' }).click();
  await expect(page.getByLabel('Sample SYNTH1 strandedness')).toBeFocused();
  await page.getByRole('region', { name: 'Active cell guidance' }).getByRole('button', { name: 'reverse' }).click();
  await expect(page.getByLabel('Sample SYNTH1 strandedness')).toHaveValue('reverse');
  expect(telemetry.createCount).toBe(0);
});

test('skip-all preserves skipped reference even when compatible reference arrives late', async ({ page }) => {
  let releaseRefs!: () => void;
  const referenceGate = new Promise<void>((resolve) => { releaseRefs = resolve; });
  const { telemetry, readDraft } = await setupBulkMock(page, {
    strandednessEnum: ['forward', 'reverse', 'unstranded', 'auto'],
    profiles: [{ reference_profile_revision_id: 'ref2', name: 'Synthetic Ref2', ready: true }],
    referenceGate,
  });

  await page.goto(`/workflows/${workflow.workflow_id}/new-run`);
  await page.getByRole('button', { name: 'Scan files & confirm pairs' }).click();
  await page.getByLabel('Controlled intake root').selectOption('intake');
  await page.getByRole('button', { name: 'Scan & Propose Pairs' }).click();

  const suggestions = page.getByRole('region', { name: 'Suggested draft completions' });
  await expect(suggestions.getByText('Checking…')).toBeVisible();
  await page.getByRole('button', { name: 'Skip all suggestions' }).click();

  releaseRefs();
  await expect(suggestions.getByText(/Only compatible ready reference on this site: Synthetic Ref2/)).toBeVisible();
  await expect(suggestions.getByLabel(/^reference_id/)).toHaveValue('');
  await expect(suggestions.getByLabel(/^reference_id/)).toBeDisabled();
  await expect(suggestions.getByLabel('Include reference_id')).not.toBeChecked();

  await page.getByRole('button', { name: 'Apply Confirmed Pairs' }).click();
  await expect(page.getByText('Draft saved · revision 1')).toBeVisible();
  expect(telemetry.putCount).toBe(1);
  expect(readDraft().sample_rows[0]?.cells.reference_id ?? '').toBe('');

  await page.reload();
  await expect(page.getByText('Draft saved · revision 1')).toBeVisible();
  await expect(page.getByLabel('Sample SYNTH1 library_id')).toHaveValue('');
  await expect(page.getByLabel('Sample SYNTH1 lane_id')).toHaveValue('');
  await expect(page.getByLabel('Sample SYNTH1 strandedness')).toHaveValue('');
  expect(readDraft().sample_rows[0]?.cells.reference_id ?? '').toBe('');
  expect(telemetry.createCount).toBe(0);
});

test('reference_id schema default never bypasses site compatible reference verification', async ({ page }) => {
  const { telemetry, readDraft } = await setupBulkMock(page, {
    strandednessEnum: ['forward', 'reverse', 'unstranded', 'auto'],
    profiles: [{ reference_profile_revision_id: 'ref2', name: 'Synthetic Ref2', ready: true }],
    referenceDefault: 'unlisted-v7',
  });

  await page.goto(`/workflows/${workflow.workflow_id}/new-run`);
  await page.getByRole('button', { name: 'Scan files & confirm pairs' }).click();
  await page.getByLabel('Controlled intake root').selectOption('intake');
  await page.getByRole('button', { name: 'Scan & Propose Pairs' }).click();

  const suggestions = page.getByRole('region', { name: 'Suggested draft completions' });
  await expect(suggestions.getByLabel(/^reference_id/)).toHaveValue('ref2');
  expect(telemetry.refCount).toBe(1);

  await page.getByRole('button', { name: 'Apply Confirmed Pairs' }).click();
  await expect(page.getByText('Draft saved · revision 2')).toBeVisible();
  await expect(page.getByLabel('Sample SYNTH1 reference_id')).toHaveValue('ref2');

  await page.reload();
  await expect(page.getByText('Draft saved · revision 2')).toBeVisible();
  await expect(page.getByLabel('Sample SYNTH1 reference_id')).toHaveValue('ref2');
  expect(readDraft().sample_rows[0]?.cells.reference_id).toBe('ref2');
  expect(telemetry.createCount).toBe(0);
});

test('preserve manually selected reference across Skip all suggestions and Restore suggestions in multi-reference workflows', async ({ page }) => {
  const { telemetry, readDraft } = await setupBulkMock(page, {
    strandednessEnum: ['forward', 'reverse', 'unstranded', 'auto'],
    profiles: [
      { reference_profile_revision_id: 'ref2', name: 'Synthetic Ref2', ready: true },
      { reference_profile_revision_id: 'ref3', name: 'Synthetic Ref3', ready: true },
    ],
  });

  await page.goto(`/workflows/${workflow.workflow_id}/new-run`);
  await page.getByRole('button', { name: 'Scan files & confirm pairs' }).click();
  await page.getByLabel('Controlled intake root').selectOption('intake');
  await page.getByRole('button', { name: 'Scan & Propose Pairs' }).click();

  const suggestions = page.getByRole('region', { name: 'Suggested draft completions' });
  await expect(suggestions).toContainText('2 compatible ready references are available');
  await suggestions.getByLabel(/^reference_id/).selectOption('ref3');
  await expect(suggestions.getByLabel(/^reference_id/)).toHaveValue('ref3');

  // Uncheck lane_id and Restore suggestions -> lane_id restores, hand-picked ref3 stays.
  await suggestions.getByLabel('Include lane_id').click();
  await page.getByRole('button', { name: 'Restore suggestions' }).click();
  await expect(suggestions.getByLabel(/^lane_id/)).toHaveValue('local-lane-1');
  await expect(suggestions.getByLabel(/^reference_id/)).toHaveValue('ref3');

  // Skip all suggestions -> suggested fields skip while hand-picked ref3 stays selected and submits.
  await page.getByRole('button', { name: 'Skip all suggestions' }).click();
  await expect(suggestions.getByLabel(/^lane_id/)).toBeDisabled();
  await expect(suggestions.getByLabel(/^library_id/)).toBeDisabled();
  await expect(suggestions.getByLabel(/^strandedness/)).toBeDisabled();
  await expect(suggestions.getByLabel(/^reference_id/)).toBeEnabled();
  await expect(suggestions.getByLabel(/^reference_id/)).toHaveValue('ref3');

  await page.getByRole('button', { name: 'Apply Confirmed Pairs' }).click();
  await expect(page.getByText('Draft saved · revision 2')).toBeVisible();
  await expect(page.getByLabel('Sample SYNTH1 reference_id')).toHaveValue('ref3');

  await page.reload();
  await expect(page.getByText('Draft saved · revision 2')).toBeVisible();
  await expect(page.getByLabel('Sample SYNTH1 reference_id')).toHaveValue('ref3');
  await expect(page.getByLabel('Sample SYNTH1 lane_id')).toHaveValue('');
  expect(readDraft().sample_rows[0]?.cells.reference_id).toBe('ref3');
  expect(readDraft().sample_rows[0]?.cells.lane_id ?? '').toBe('');
  expect(telemetry.createCount).toBe(0);
});

for (const fileCount of [100, 2000]) {
  test(`reviews ${fileCount} files and confirms the entire batch once`, async ({ page }) => {
    const { telemetry } = await setupBulkMock(page, { strandednessEnum: [], profiles: [], fileCount });
    await page.goto(`/workflows/${workflow.workflow_id}/new-run`);
    await page.getByRole('button', { name: 'Select files' }).click();
    await page.getByLabel('Controlled intake root').selectOption('intake');
    const before = await page.locator('*').count();
    await page.getByRole('button', { name: 'Scan folder' }).click();
    const confirm = page.getByRole('button', { name: 'Add files to draft' });
    await expect(confirm).toBeEnabled();
    const added = await page.locator('*').count() - before;
    console.log({ fileCount, added, requests: telemetry.scanCount });
    expect(added).toBeLessThan(1000);
    await expect(confirm).toHaveAccessibleDescription(new RegExp('Confirmation applies to all ' + fileCount + ' changes'));
    const region = page.getByRole('region', { name: /^Proposed changes / });
    await expect(region.getByRole('listitem')).toHaveCount(100);
    await expect(page.getByText(/batch\/S0\.tsv/)).toHaveCount(1);
    const selector = page.getByRole('combobox', { name: 'Proposed changes page' });
    if (fileCount > 100) {
      await selector.press('Space');
      await page.keyboard.press('End');
      await page.keyboard.press('Enter');
      await expect(selector).toHaveValue('19');
      await selector.press('Tab');
      await expect(region).toBeFocused();
      await expect(region).toHaveAccessibleName('Proposed changes 1901–2000 of 2000');
      await expect(page.getByText(/batch\/S0\.tsv/)).toHaveCount(0);
    } else {
      await expect(selector).toHaveCount(0);
      await region.focus();
    }
    await region.press('End');
    const last = region.getByRole('listitem').last();
    await expect(last).toBeInViewport();
    await expect(last).toContainText('input_file=batch/S' + (fileCount - 1) + '.tsv');
    await expect(last).toContainText('2.0 KiB · Modified 2026-12-18T09:00:00Z');
    await expectNoOverflow(page);
    if (captureDir) await page.screenshot({ path: join(captureDir, 'review-' + fileCount + '.png') });
    expect(telemetry.scanCount).toBe(fileCount / 100);
    expect(telemetry.putCount).toBe(0);
    await page.keyboard.press('Tab');
    await expect(confirm).toBeFocused();
    await page.keyboard.press('Enter');
    await expect(page.getByText(/Files confirmed/)).toBeVisible();
    await page.reload();
    await expect(page.getByText(/Files confirmed/)).toBeVisible();
    await page.getByRole('button', { name: 'Review', exact: true }).click();
    const preview = page.getByRole('region', { name: 'Submission preview' });
    for (let start = 0; start < fileCount; start += 100) {
      if (start) await page.getByRole('button', { name: 'Next page' }).click();
      await expect(preview.locator('tbody tr td:last-child')).toHaveText(
        Array.from({ length: 100 }, (_, i) => 'batch/S' + (i + start) + '.tsv'),
      );
    }
    expect(telemetry.putBodies).toEqual([expect.objectContaining({
      commands: [{ type: 'apply_pairing', pairing_proposal_id: 'prop-synth-1', proposal_digest: digestSha }],
    })]);
    expect(telemetry.createCount).toBe(0);
  });
}

test('a conflict on the final scan page blocks the whole batch on the first preview page', async ({ page }) => {
  const { telemetry } = await setupBulkMock(page, { strandednessEnum: [], profiles: [], fileCount: 101, conflict: true });
  await page.goto(`/workflows/${workflow.workflow_id}/new-run`);
  await page.getByRole('button', { name: 'Select files' }).click();
  await page.getByLabel('Controlled intake root').selectOption('intake');
  await page.getByRole('button', { name: 'Scan folder' }).click();
  const issues = page.getByRole('region', { name: /^Scan issues / });
  await expect(issues).toContainText('first/same.tsv');
  await expect(issues).toContainText('second/same.tsv');
  await expect(page.getByRole('button', { name: 'Add files to draft' })).toBeDisabled();
  await page.getByRole('combobox', { name: 'Proposed changes page' }).selectOption('1');
  await expect(page.getByText('input_file=batch/S100.tsv')).toBeVisible();
  await expect(issues).toBeVisible();
  await expect(page.getByRole('button', { name: 'Add files to draft' })).toBeDisabled();
  expect(telemetry.putCount).toBe(0);
});

test('sample details keep paired inputs in draft order through filtering, pasting and reload', async ({ page }) => {
  const { telemetry, readDraft } = await setupBulkMock(page, { strandednessEnum: [], profiles: [], fileCount: 101 });
  const button = (name: string) => page.getByRole('button', { name, exact: true });
  await page.goto(`/workflows/${workflow.workflow_id}/new-run`);
  await button('Select files').click();
  await page.getByLabel('Controlled intake root').selectOption('intake');
  await button('Scan folder').click();
  await button('Add files to draft').click();
  await expect(page.getByText(/Files confirmed/)).toBeVisible();
  const before = readDraft();
  await button('Sort sample ↑').click();
  await button('Sample details').click();
  const dialog = page.getByRole('dialog', { name: 'Sample details' });
  const grid = dialog.getByRole('region', { name: 'Edit sample details' });
  expect(await grid.locator('tbody input').count()).toBeLessThan(101 * 6);
  await grid.getByLabel('Record 10 Display name').fill('discard this');
  await button('Cancel').click();

  await page.getByLabel('Filter records').fill('S1');
  await button('Sample details').click();
  await dialog.getByLabel('Record 11 Source ID').fill('0003');
  await capture(page, 'sample-details.png');
  await button('Paste TSV').click();
  const paste = dialog.getByLabel('Sample details TSV');
  await paste.fill('sample_id\tdisplay_name\tbatch_id\nS10\tRepeat\t001\nS8\tRepeat\t1');
  await expect(dialog.getByRole('alert')).toContainText('outside');
  await expect(button('Apply details')).toBeDisabled();
  await page.setViewportSize({ width: 390, height: 844 });
  await paste.fill('sample_id\tdisplay_name\tbatch_id\nS10\tRepeat\t001\nS19\tRepeat\t1');
  await expect(dialog.getByLabel('Record 11 Batch ID')).toHaveValue('001');
  await expect(dialog.getByLabel('Record 20 Batch ID')).toHaveValue('1');
  await expect(dialog.getByRole('status')).toContainText('2 records will change');
  await expectNoOverflow(page);
  expect(await dialog.evaluate(el => el.scrollWidth - el.clientWidth)).toBe(0);
  await capture(page, 'sample-details-mobile.png');
  expect(telemetry.putCount).toBe(1);
  await button('Apply details').click();
  await expect(page.getByText('Draft saved · revision 2')).toBeVisible();
  const after = readDraft();
  expect(after.pairing_confirmation).toEqual(before.pairing_confirmation);
  expect(after.sample_rows).toEqual(before.sample_rows.map((row, index) =>
    index === 10 ? { ...row, annotations: { source_id: '0003', display_name: 'Repeat', batch_id: '001' } } :
    index === 19 ? { ...row, annotations: { display_name: 'Repeat', batch_id: '1' } } : row));
  await page.reload();
  await expect(page.getByText(/Files confirmed/)).toBeVisible();
  await page.getByLabel('Filter records').fill('repeat');
  await expect(page.getByText('Repeat', { exact: true })).toHaveCount(2);
  await expect(page.getByLabel('Sample S10 sample')).toHaveValue('S10');
  await expectNoOverflow(page);
  await button('Review').click();
  const row = page.getByRole('region', { name: 'Submission preview' }).getByRole('row').filter({ hasText: 'batch/S10.tsv' });
  await expect(row).toContainText('Repeat');
  await expect(row).toContainText('S10');
  await button('Edit inputs').click();
  await page.getByLabel('Sample S10 sample').fill('S1000');
  await expect(page.getByText('Draft saved · revision 3')).toBeVisible();
  expect(readDraft().pairing_confirmation).toBeNull();
  expect(telemetry.createCount).toBe(0);
});
