import { execFileSync } from 'node:child_process';
import { cp, readFile } from 'node:fs/promises';
import { join } from 'node:path';
import { expect, type Page } from '@playwright/test';
import { test, rows, sha, type Site } from './site';

function draftURL(site: Site) {
  return site.origin + '/api/v1/workflows/' + site.workflow + '/intake-draft';
}
async function openDraft(page: Page, site: Site, sampleRows = rows) {
  const url = draftURL(site);
  const draft = await (await page.request.get(url)).json();
  const csrf = (await page.context().cookies()).find(c => c.name === 'helixweave_csrf');
  const saved = await page.request.put(url, {
    headers: { Origin: site.origin, 'X-CSRF-Token': csrf!.value },
    data: { draft_id: draft.draft_id, contract_sha256: draft.contract_sha256, base_revision: draft.revision,
      sample_rows: sampleRows, config: {}, options: {} },
  });
  await expect(saved).toBeOK();
  await page.goto(site.origin + '/workflows/' + site.workflow + '/new-run');
  await expect(page.getByTestId('author-workbench')).toBeVisible();
  return (await saved.json()).revision;
}
async function createRun(page: Page, site: Site, sampleRows: typeof rows) {
  await openDraft(page, site, sampleRows);
  await page.getByRole('button', { name: /Review/ }).click();
  await page.getByRole('button', { name: 'Issue Snapshot' }).click();
  await page.getByRole('button', { name: 'Create Run (does not start)' }).click();
  await page.waitForURL('**/runs/*?view=evidence');
  return new URL(page.url()).pathname.split('/').pop()!;
}
async function publish(page: Page, site: Site, sampleRows = rows) {
  const run = await createRun(page, site, sampleRows);
  await page.getByRole('button', { name: 'Run Preflight' }).click();
  await page.getByRole('button', { name: 'Start initial Attempt' }).click();
  await expect(page.getByText('Run succeeded', { exact: true })).toBeVisible({ timeout: 30_000 });
  const state = await (await page.request.get(site.origin + '/api/v1/runs/' + run)).json();
  expect(state.attempts).toHaveLength(1);
  return { run, attempt: state.attempts[0].attempt_id as string, generation: state.run.current_generation_id as string };
}

test('the embedded Pack catalog reports an admitted site', { tag: '@packs' }, async ({ page }) => {
  await expect(page.getByRole('heading', { name: 'Sample fragment count' })).toBeVisible();
  await expect(page.getByText('Environment Ready')).toBeVisible();
  await page.getByRole('button', { name: 'Switch to Dark Room' }).click();
  await expect(page.locator('html')).toHaveAttribute('data-theme', 'dark-room');
});

test('author validates the full 96-row draft and issues a snapshot', { tag: '@author' }, async ({ page, site }) => {
  await openDraft(page, site);
  await page.getByRole('button', { name: /Samples/ }).click();
  await expect(page.getByRole('heading', { name: 'Sample Sheet · 96 rows' })).toBeVisible();
  await page.getByRole('button', { name: /Review/ }).click();
  await page.getByRole('button', { name: 'Shadow Validate' }).click();
  await expect(page.getByText('Scientific Validation Passed')).toBeVisible();
  await expect(page.getByRole('button', { name: 'Create Run (does not start)' })).toBeDisabled();
  await page.getByRole('button', { name: 'Issue Snapshot' }).click();
  await expect(page.getByRole('button', { name: 'Create Run (does not start)' })).toBeEnabled();
  expect((await (await page.request.get(site.origin + '/api/v1/runs')).json()).runs).toEqual([]);
});

test('evidence reads each log stream for the selected Attempt', { tag: '@evidence' }, async ({ page, site }) => {
  const { attempt } = await publish(page, site);
  await expect(page.getByLabel('Attempt', { exact: true })).toHaveValue(attempt);
  await page.getByRole('button', { name: 'UNASSIGNED custom SUCCEEDED' }).click();
  await page.getByRole('button', { name: '.command.err · Open Full Log' }).click();
  await expect(page.getByLabel('Full task log')).toContainText('No log bytes returned.');
  const stdout = page.waitForResponse(r => new URL(r.url()).searchParams.get('artifact_id') === attempt + '.stdout');
  await page.getByRole('button', { name: 'stdout', exact: true }).click();
  expect((await stdout).status()).toBe(200);
  await expect(page.getByLabel('Full task log')).toContainText('4656');
  await page.getByRole('button', { name: '.command.err', exact: true }).click();
  await expect(page.getByLabel('Full task log')).toContainText('No log bytes returned.');
  const revised = structuredClone(rows);
  revised[0].cells.fragments = '2';
  const next = await publish(page, site, revised);
  expect(next.attempt).not.toBe(attempt);
  await page.getByRole('button', { name: 'UNASSIGNED custom SUCCEEDED' }).click();
  await page.getByRole('button', { name: '.command.err · Open Full Log' }).click();
  await page.getByRole('button', { name: 'stdout', exact: true }).click();
  await expect(page.getByLabel('Full task log')).toContainText('4657');
  const cross = await page.request.get(site.origin + '/api/v1/runs/' + next.run + '/logs',
    { params: { artifact_id: attempt + '.stdout' } });
  expect(cross.status()).toBe(404);
  expect((await cross.json()).code).toBe('NOT_FOUND');
});

test('handoff download equals the verified standalone generation', { tag: '@handoff' }, async ({ page, site }, info) => {
  const { run, attempt, generation } = await publish(page, site);
  await page.getByRole('link', { name: 'Bundle & Tracks' }).click();
  await expect(page.getByText('SHA-256 Verified')).toBeVisible();
  await expect(page.getByLabel('Generation pin · never auto-fallback')).toHaveValue(generation);
  const download = page.waitForEvent('download');
  await page.getByRole('button', { name: 'Download original' }).click();
  const bytes = await readFile((await (await download).path())!);
  const dir = info.outputPath('generation');
  await cp(join(site.bundleRoot, 'runs', run, 'generations', generation), dir, { recursive: true });
  expect(bytes).toEqual(await readFile(join(dir, 'bundle.json')));
  const canonical = execFileSync(site.binary, ['bundle', 'handoff', run, '--generation', generation, '--raw-canonical'], {
    env: { HELIXWEAVE_URL: site.origin, HELIXWEAVE_TOKEN: site.token },
  });
  expect(canonical).toEqual(bytes);
  expect(JSON.parse(bytes.toString())).toMatchObject({ run_id: run, attempt_id: attempt, generation_id: generation });
  expect(JSON.parse(await readFile(join(dir, 'qc.json'), 'utf8')).metrics).toContainEqual(
    expect.objectContaining({ metric_key: 'fragments', scope: { kind: 'run' }, status: 'measured',
      value_decimal: '4656', unit: 'count', source_artifact_ids: ['counts'] }));
  expect(await readFile(join(dir, 'results', 'counts.tsv'), 'utf8')).toBe('fragments\n4656\n');
  expect(JSON.parse(await readFile(join(dir, 'result-contract.json'), 'utf8')).schema_version).toBe('1.1');
  expect(JSON.parse(await readFile(join(dir, 'manifest.json'), 'utf8')).files['bundle.json'].sha256).toBe(sha(bytes));
  const offline = execFileSync(site.binary, ['bundle', 'verify', '.', '--json'], { cwd: dir, env: {} });
  expect(JSON.parse(offline.toString())).toMatchObject({ ok: true, generation_id: generation, issues: [] });
});

test('AgentDock rejects or applies both reviewed rows in one CAS', { tag: '@agent-dock' }, async ({ page, site }) => {
  const revision = await openDraft(page, site);
  const url = draftURL(site);
  const writes: string[] = [];
  page.on('request', r => { if (r.method() === 'PUT' && r.url() === url) writes.push(r.method()); });
  await page.getByRole('button', { name: 'Agent', exact: true }).click();
  const propose = async () => {
    await page.getByLabel('Request', { exact: true }).fill('Review two sample labels');
    await page.getByRole('button', { name: 'Send metadata-only request' }).click();
    const diff = page.getByLabel('Draft Patch Card');
    for (const [i, original] of ['S001', 'S002'].entries()) {
      const row = diff.getByRole('row').filter({ hasText: 'row-' + original + '.sample' });
      await expect(row.getByRole('cell').nth(1)).toContainText(original);
      await expect(row.getByRole('cell').nth(2)).toContainText('Revised' + i);
    }
  };
  await propose();
  await page.getByRole('button', { name: 'Reject all' }).click();
  await expect(page.getByLabel('Draft Patch Card')).toHaveCount(0);
  expect((await (await page.request.get(url)).json()).revision).toBe(revision);
  expect(writes).toHaveLength(0);
  await propose();
  await page.getByRole('button', { name: 'Apply whole patch via CAS' }).click();
  await expect(page.getByText(/One conditional draft PUT completed/)).toBeVisible();
  const saved = await (await page.request.get(url)).json();
  expect(saved.revision).toBe(revision + 1);
  expect(saved.sample_rows.slice(0, 2).map((r: typeof rows[number]) => r.cells.sample)).toEqual(['Revised0', 'Revised1']);
  expect(writes).toHaveLength(1);
  expect(site.calls).toEqual(Array(2).fill({ cookie: false, authorization: false }));
});
