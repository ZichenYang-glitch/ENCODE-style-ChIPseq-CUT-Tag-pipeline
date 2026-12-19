import { execFileSync } from 'node:child_process';
import { cp, readFile } from 'node:fs/promises';
import { join } from 'node:path';
import { expect, type Page } from '@playwright/test';
import { readResultZip } from '../e2e/readResultZip';
import { test, rows, sha, type Site } from './site';

function draftURL(site: Site) {
  return site.origin + '/api/v1/workflows/' + site.workflow + '/intake-draft';
}

async function expectNoPageOverflow(page: Page) {
  await expect.poll(() => page.evaluate(() => document.documentElement.scrollWidth - window.innerWidth)).toBeLessThanOrEqual(0);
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
  await page.getByRole('button', { name: 'Prepare run' }).click();
  await page.waitForURL('**/runs/*?view=evidence');
  return new URL(page.url()).pathname.split('/').pop()!;
}
async function publish(page: Page, site: Site, sampleRows = rows) {
  const run = await createRun(page, site, sampleRows);
  await page.getByRole('button', { name: 'Start run' }).click();
  await expect(page.getByRole('region', { name: 'Run status' }).getByText('Results published', { exact: true })).toBeVisible({ timeout: 30_000 });
  const state = await (await page.request.get(site.origin + '/api/v1/runs/' + run)).json();
  expect(state.attempts).toHaveLength(1);
  return { run, attempt: state.attempts[0].attempt_id as string, generation: state.run.current_generation_id as string };
}

test('the embedded Pack catalog reports an admitted site', { tag: '@packs' }, async ({ page }) => {
  await expect(page.getByRole('heading', { name: 'Sample fragment count' })).toBeVisible();
  await expect(page.getByText('Environment Ready')).toBeVisible();
  await page.getByRole('button', { name: 'Switch to Dark Room' }).click();
  await expect(page.locator('html')).toHaveAttribute('data-theme', 'dark-room');
  const nav = page.getByRole('navigation', { name: 'Workspace' });
  const runs = nav.getByRole('link', { name: 'Runs' });
  const workflows = nav.getByRole('link', { name: 'Workflows' });
  await expect(workflows).toHaveAttribute('aria-current', 'page');
  await expect(runs).toBeInViewport();
  await page.setViewportSize({ width: 390, height: 844 });
  await expect(workflows).toBeInViewport();
  await runs.click();
  await expect(runs).toHaveAttribute('aria-current', 'page');
  await page.getByRole('link', { name: /Sample fragment count/ }).click();
  await expect(workflows).toHaveAttribute('aria-current', 'page');
  await expect(page.getByText('Parameters and sample columns')).toBeVisible();
  await expect(page.getByTestId('author-workbench')).toHaveCount(0);
  await page.getByRole('link', { name: 'New Run', exact: true }).click();
  await expect(page.getByTestId('author-workbench')).toBeVisible();
  await expect(page.locator('html')).toHaveAttribute('data-theme', 'dark-room');
  await expectNoPageOverflow(page);
});

test.describe('Mixed workflow catalog', () => {
  test.use({ packSet: 'catalog' });

  test('only a ready workflow opens an input draft', { tag: '@packs' }, async ({ page }) => {
    const catalog = page.getByTestId('pack-catalog');
    const nav = page.getByRole('navigation', { name: 'Workspace' });
    const requests: string[] = [];
    page.on('request', request => {
      if (request.method() !== 'GET' || request.url().endsWith('/intake-draft')) {
        requests.push(request.method() + ' ' + new URL(request.url()).pathname);
      }
    });
    await expect(catalog.getByRole('status')).toContainText('1 of 3 ready');
    await expect(catalog.getByText(/workflow runtime is unavailable/)).toBeVisible();
    await expect(catalog.getByRole('link', { name: 'New Run' })).toHaveAttribute('href', '/workflows/browser-count/new-run');
    const quick = catalog.getByRole('article').filter({ hasText: 'Quick count' });
    await expect(quick.getByRole('link', { name: 'View workflow' })).toHaveAttribute('href', '/workflows/browser-count');
    const preview = catalog.getByRole('article').filter({ hasText: 'Sample fragment count' });
    await expect(preview.getByText('Read only', { exact: true })).toBeVisible();
    await preview.getByRole('link', { name: 'Inspect Pack' }).click();
    await expect(page).toHaveURL(/\/workflows\/sample-count$/);
    await expect(page.getByText('Parameters and sample columns')).toBeVisible();
    await page.getByRole('button', { name: 'Search workspace' }).click();
    await page.getByRole('button', { name: /Batch count.*Needs setup/ }).click();
    await expect(page).toHaveURL(/\/workflows\/second-count$/);
    await expect(page.getByRole('alert')).toContainText('workflow runtime is unavailable');
    await page.getByLabel('Environment readiness').locator('summary').click();
    await expect(page.getByText('RUNTIME_UNAVAILABLE', { exact: true })).toBeVisible();
    await nav.getByRole('link', { name: 'Workflows', exact: true }).click();
    await expect(catalog).toBeVisible();
    expect(requests).toEqual([]);
    await catalog.getByRole('link', { name: 'New Run' }).click();
    await expect(page.getByTestId('author-workbench')).toBeVisible();
    expect(requests).toEqual(['GET /api/v1/workflows/browser-count/intake-draft']);
  });
});

test('author previews 96 rows then prepares one run without starting', { tag: '@author' }, async ({ page, site }) => {
  await page.getByRole('link', { name: 'New Run', exact: true }).click();
  await expect(page.getByRole('button', { name: 'Inputs', exact: true })).toBeVisible();
  await expect(page.getByRole('heading', { name: '0 records' })).toBeVisible();
  await page.getByRole('button', { name: 'Import TSV' }).click();
  const table = page.getByLabel('Table with header');
  const append = page.getByRole('button', { name: 'Append records' });
  await table.fill('sample\nS001');
  await expect(append).toBeDisabled();
  await expect(page.getByRole('dialog').getByRole('alert')).toContainText('fragments');
  await expect(page.getByRole('radio', { name: 'Replace all' })).toHaveCount(0);
  await table.fill(['fragments\tsample', ...rows.map(({ cells }) => cells.fragments + '\t' + cells.sample)].join('\n'));
  await append.click();
  await expect(page.getByRole('heading', { name: '96 distinct samples · 96 records' })).toBeVisible();
  await expect(page.getByText(/Draft saved · revision 1/)).toBeVisible();
  const saved = await (await page.request.get(draftURL(site))).json();
  expect(saved.sample_rows.map((row: typeof rows[number]) => row.cells)).toEqual(rows.map(row => row.cells));
  await page.getByRole('link', { name: 'Workflows', exact: true }).click();
  await expect(page.getByTestId('pack-catalog')).toContainText('96 records');
  await page.getByRole('link', { name: 'Resume Draft' }).click();
  await expect(page.getByRole('heading', { name: '96 distinct samples · 96 records' })).toBeVisible();
  await page.setViewportSize({ width: 390, height: 844 });
  const sheet = page.getByLabel('Virtual sample sheet');
  expect(await sheet.evaluate(el => el.scrollWidth - el.clientWidth)).toBe(0);
  await expect(sheet.getByRole('button', { name: 'Remove record 1', exact: true })).toBeInViewport({ ratio: 1 });
  await page.setViewportSize({ width: 1440, height: 900 });
  await page.getByRole('button', { name: /Review/ }).click();
  const modes: string[] = [];
  page.on('request', request => {
    if (request.url().endsWith('/validate')) modes.push(request.postDataJSON().mode);
  });
  await page.getByText('Check without saving a copy').click();
  await page.getByRole('button', { name: 'Check only' }).click();
  await expect(page.getByText('Check passed · No copy saved')).toBeVisible();
  expect(modes).toEqual(['shadow']);
  await expect(page.getByText('Checked input details')).toHaveCount(0);
  expect((await (await page.request.get(site.origin + '/api/v1/runs')).json()).runs).toEqual([]);
  await page.getByRole('button', { name: 'Prepare run' }).click();
  await expect(page.getByRole('button', { name: 'Start run' })).toBeEnabled();
  expect(modes).toEqual(['shadow', 'issue_snapshot']);
  const { runs } = await (await page.request.get(site.origin + '/api/v1/runs')).json();
  expect(runs).toHaveLength(1);
  const receipt = await (await page.request.get(site.origin + '/api/v1/runs/' + runs[0].run_id)).json();
  expect(receipt.run.state).toBe('planned');
  expect(receipt.attempts).toEqual([]);
});

test('author retries a lost receipt with the original snapshot and key', { tag: '@author' }, async ({ page, site }) => {
  await openDraft(page, site, rows.slice(0, 1));
  const writes: string[] = [];
  const requests: unknown[] = [];
  page.on('request', request => {
    if (request.method() === 'POST') writes.push(new URL(request.url()).pathname.split('/').pop()!);
  });
  // Let SQLite commit, then truncate the receipt before the browser can read the run ID.
  await page.route('**/workflows/*/runs', async route => {
    requests.push(route.request().postDataJSON());
    if (requests.length === 1) {
      const response = await route.fetch();
      await expect(response).toBeOK();
      return route.fulfill({ response, body: '{' });
    }
    return route.continue();
  });
  const inventory = async () => (await (await page.request.get(site.origin + '/api/v1/runs')).json()).runs;
  await page.getByRole('button', { name: 'Review', exact: true }).click();
  await page.getByRole('button', { name: 'Prepare run' }).click();
  await expect(page.getByRole('button', { name: 'Retry preparation' })).toBeEnabled();
  const first = await inventory();
  expect(first).toHaveLength(1);
  expect(first[0].state).toBe('created');
  expect(writes).toEqual(['validate', 'runs']);
  await page.getByRole('button', { name: 'Retry preparation' }).click();
  await expect(page.getByRole('button', { name: 'Start run' })).toBeEnabled();
  const id = first[0].run_id;
  await expect(page).toHaveURL(site.origin + '/runs/' + id + '?view=evidence');
  expect(requests).toHaveLength(2);
  expect(requests[1]).toEqual(requests[0]);
  expect(writes).toEqual(['validate', 'runs', 'runs', 'preflight']);
  expect(await inventory()).toHaveLength(1);
  const receipt = await (await page.request.get(site.origin + '/api/v1/runs/' + id)).json();
  expect(receipt.run.state).toBe('planned');
  expect(receipt.attempts).toEqual([]);

  // A deliberate new preparation of the same saved draft must still be possible.
  await page.goBack();
  await page.getByRole('button', { name: 'Review', exact: true }).click();
  expect(writes).toEqual(['validate', 'runs', 'runs', 'preflight']);
  await page.getByRole('button', { name: 'Prepare run' }).click();
  await expect(page.getByRole('button', { name: 'Start run' })).toBeEnabled();
  expect(writes.slice(4)).toEqual(['validate', 'runs', 'preflight']);
  expect(await inventory()).toHaveLength(2);
});

test('author can append, cancel and replace the whole draft without submitting it', { tag: '@author' }, async ({ page, site }) => {
  const revision = await openDraft(page, site, rows.slice(0, 2));
  const writes: string[] = [];
  page.on('request', request => {
    if (request.method() !== 'GET') writes.push(request.method() + ' ' + request.url());
  });
  const open = page.getByRole('button', { name: 'Import TSV' });
  const dialog = page.getByRole('dialog', { name: 'Import TSV' });
  const table = dialog.getByLabel('Table with header');
  const replace = dialog.getByRole('radio', { name: 'Replace all' });
  await open.click();
  await table.fill('sample\tfragments\nS003\t3');
  await expect(dialog.getByRole('status')).toContainText('Keep 2 records · Add 1 new record');
  await dialog.getByRole('button', { name: 'Append records' }).click();
  await expect(page.getByText(`Draft saved · revision ${revision + 1}`)).toBeVisible();
  const previous = await (await page.request.get(draftURL(site))).json();
  expect(previous.sample_rows).toEqual([...rows.slice(0, 2), { row_id: expect.any(String), cells: rows[2].cells }]);

  await page.setViewportSize({ width: 390, height: 844 });
  const text = 'sample\tfragments\nS001\t0\nNew\t7';
  await open.click();
  await replace.check();
  await table.fill(text);
  await expect(dialog.getByRole('status')).toContainText('Replace 3 records with 2 records');
  await expect(dialog.getByRole('status')).toContainText('1 added · 2 removed · 1 edited · 0 unchanged');
  await expect(dialog.getByRole('status')).toContainText('Edited · Record 1 → TSV line 2 · fragments');
  await expectNoPageOverflow(page);
  await table.press('Escape');
  await expect(dialog).toBeHidden();
  expect((await (await page.request.get(draftURL(site))).json()).revision).toBe(revision + 1);
  await open.click();
  await expect(dialog.getByRole('radio', { name: 'Append' })).toBeChecked();
  await table.fill(text);
  await replace.check();
  await dialog.getByRole('button', { name: 'Replace records' }).click();
  await expect(page.getByText(`Draft saved · revision ${revision + 2}`)).toBeVisible();
  const saved = await (await page.request.get(draftURL(site))).json();
  expect(saved.sample_rows.map((row: typeof rows[number]) => row.cells)).toEqual([
    { sample: 'S001', fragments: '0' }, { sample: 'New', fragments: '7' },
  ]);
  expect(saved.sample_rows[0].row_id).not.toBe(previous.sample_rows[0].row_id);
  expect(writes).toEqual(Array(2).fill('PUT ' + draftURL(site)));
});

test('a replacement fits a full draft but cannot overwrite a newer tab', { tag: '@author' }, async ({ page, site }) => {
  const full = Array.from({ length: 2_000 }, (_, i) => ({
    row_id: 'r-' + i, cells: { sample: 'S' + i, fragments: String(i) },
  }));
  const revision = await openDraft(page, site, full);
  const other = await page.context().newPage();
  await other.goto(page.url());
  await expect(other.getByRole('button', { name: 'Add row' })).toBeDisabled();
  await other.getByRole('button', { name: 'Import TSV' }).click();
  await other.getByLabel('Table with header').fill('sample\tfragments\nNew\t5');
  await expect(other.getByRole('button', { name: 'Append records' })).toBeDisabled();
  await other.getByRole('radio', { name: 'Replace all' }).check();
  await expect(other.getByRole('dialog')).toContainText('Replace 2000 records with 1 record');
  await expect(other.getByRole('dialog')).toContainText('1 added · 2000 removed · 0 edited · 0 unchanged');

  await page.getByLabel('Sample S0 fragments').fill('42');
  await expect(page.getByText(`Draft saved · revision ${revision + 1}`)).toBeVisible();
  const response = other.waitForResponse(r => r.url() === draftURL(site) && r.request().method() === 'PUT');
  await other.getByRole('button', { name: 'Replace records' }).click();
  expect((await response).status()).toBe(409);
  await expect(other.getByText(/409 REVISION\/CONTRACT CONFLICT/)).toBeVisible();
  await expect(other.getByLabel('Sample New fragments')).toHaveValue('5');
  await expect(other.getByRole('button', { name: 'Import TSV' })).toBeDisabled();
  await other.getByRole('button', { name: 'Load server draft' }).click();
  await expect(other.getByText(`Draft saved · revision ${revision + 1}`)).toBeVisible();
  await expect(other.getByLabel('Sample S0 fragments')).toHaveValue('42');
  await other.close();
});

test('a manual edit cannot enable replacement during a pending Agent insert', { tag: '@agent-dock' }, async ({ page, site }) => {
  const revision = await openDraft(page, site, rows.slice(0, 2));
  const url = draftURL(site);
  const button = (name: string) => page.getByRole('button', { name, exact: true });
  site.proposal.commands = [{ type: 'add_rows', rows: [rows[2]] }];
  await button('Agent').click();
  await page.getByLabel('Request', { exact: true }).fill('Add one record');
  await button('Send metadata-only request').click();

  // Delay the real response until the user has edited the old table.
  const { promise, resolve } = Promise.withResolvers<void>();
  await page.route(url, async route => {
    const response = await route.fetch();
    await promise;
    await route.fulfill({ response });
  }, { times: 1 });
  try {
    await button('Apply all to draft').click();
    await expect(page.getByText(`Draft saving · revision ${revision}`)).toBeVisible();
    await page.getByLabel('Sample S001 fragments').fill('18');
    await button('Import TSV').click();
    await page.getByLabel('Table with header').fill('sample\tfragments\nNew\t5');
    await page.getByRole('radio', { name: 'Replace all' }).check();
    await expect(button('Replace records')).toBeDisabled();
  } finally {
    resolve();
  }
  await expect(page.getByText(`Draft saved · revision ${revision + 2}`)).toBeVisible();
  await button('Review again').click();
  await expect(page.getByRole('radio', { name: 'Append' })).toBeChecked();
  await page.getByRole('radio', { name: 'Replace all' }).check();
  await expect(page.getByRole('dialog', { name: 'Import TSV' })).toContainText('Replace 3 records with 1 record');
  await button('Replace records').click();
  await expect(page.getByText(`Draft saved · revision ${revision + 3}`)).toBeVisible();
  const saved = await (await page.request.get(url)).json();
  expect(saved.sample_rows).toEqual([{ row_id: expect.any(String), cells: { sample: 'New', fragments: '5' } }]);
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

test('whole-run download stays distinct from sample membership', { tag: '@handoff' }, async ({ page, site }, info) => {
  await publish(page, site, [7, 11].map((n, i) => ({ ...rows[i], cells: { ...rows[i].cells, fragments: String(n) } })));
  await page.getByRole('link', { name: 'Results', exact: true }).click();
  const status = page.getByRole('region', { name: 'Result status' });
  const summary = status.getByText('Whole-run download only');
  const download = page.getByRole('button', { name: 'Download counts.tsv', exact: true });
  await expect(summary).toBeVisible();
  await expect(status.getByText('Current handoff · Blocked')).toBeAttached();
  await expect(page.getByText('bundle.json SHA-256 Verified')).toBeVisible();
  await expect(page.getByRole('table', { name: 'QC measurements' })).toContainText('18');
  await expect(page.getByText('Recorded membership · unknown')).toBeHidden();
  for (const width of [1280, 390]) {
    await page.setViewportSize({ width, height: 844 });
    await expectNoPageOverflow(page);
    await expect(download).toBeInViewport({ ratio: 1 });
    await page.screenshot({ path: info.outputPath('count-' + width + '.png'), animations: 'disabled' });
  }
  await summary.press('Enter');
  await expect(status.getByText('No downstream handoff is listed for this version.')).toBeVisible();
  await page.getByText('QC details').press('Space');
  await expect(page.getByText('Recorded membership · unknown')).toBeVisible();
  const transfer = page.waitForEvent('download');
  await download.press('Enter');
  expect(await readFile(await (await transfer).path(), 'utf8')).toBe('fragments\n18\n');
});

test('handoff download equals the verified standalone generation', { tag: '@handoff' }, async ({ page, site }, info) => {
  const { run, attempt, generation } = await publish(page, site);
  await page.getByRole('link', { name: 'Results', exact: true }).click();
  const status = page.getByRole('region', { name: 'Result status' });
  await expect(status.getByText('Results published', { exact: true })).toBeVisible();
  await expect(status.getByRole('link', { name: '1 downloadable file' })).toBeVisible();
  await status.getByText('Whole-run download only').press('Enter');
  await expect(status.getByText('No downstream handoff is listed for this version.')).toBeVisible();
  await expect(status.getByText('Current handoff · Blocked')).toBeAttached();
  await expect(page.getByRole('region', { name: 'Workflow report' })).toHaveCount(0);
  await expect(page.getByRole('table', { name: 'QC measurements' })).toContainText('4656');
  await expect(page.getByText('bundle.json SHA-256 Verified', { exact: true })).toBeVisible();
  await expect(page.getByLabel('Result version')).toHaveCount(0);
  const infoToggle = page.getByText('Run information', { exact: true });
  await infoToggle.click();
  const header = page.getByRole('main').locator('header');
  await expect(header.getByText(run, { exact: true })).toBeVisible();
  await expect(header.getByText(site.workflow, { exact: true })).toBeVisible();
  await infoToggle.click();
  await page.setViewportSize({ width: 390, height: 844 });
  await expectNoPageOverflow(page);
  const published = await page.request.get(site.origin + '/api/v1/runs/' + run + '/generations/' + generation + '/handoff');
  await expect(published).toBeOK();
  const { manifest_sha256: digest } = await published.json();
  const command = 'helixweave bundle verify . --manifest-sha256 ' + digest + ' --json';
  await page.getByText('Verify this version offline', { exact: true }).click();
  await expect(page.getByLabel('Offline verification command')).toHaveValue(command);
  await page.context().grantPermissions(['clipboard-write', 'clipboard-read'], { origin: site.origin });
  await page.getByRole('button', { name: 'Copy verification command' }).click();
  await expect(page.getByText('Verification command copied.', { exact: true })).toBeVisible();
  expect(await page.evaluate(async value => (await navigator.clipboard.readText()) === value, command)).toBe(true);
  await expect(status.getByText('Whole-run download only')).toBeVisible();
  await expectNoPageOverflow(page);
  const qc = page.locator('#quality-checks');
  const summary = qc.locator(':scope > summary');
  await summary.click();
  await expect(qc).toHaveJSProperty('open', false);
  await status.getByRole('button', { name: 'Review quality checks' }).click();
  await expect(summary).toBeFocused();
  await expect(summary).toBeInViewport();
  const measurements = qc.getByRole('table', { name: 'QC measurements' });
  await expect(measurements.getByText('Run-level', { exact: true })).toBeVisible();
  await expect(measurements.getByText('4656', { exact: true })).toBeInViewport({ ratio: 1 });
  expect(await measurements.evaluate(el => el.parentElement!.scrollWidth - el.parentElement!.clientWidth)).toBe(0);
  const details = page.getByText('Result version and original JSON', { exact: true });
  await details.click();
  await expect(page.getByLabel('Pinned generation').getByText(generation, { exact: true })).toBeVisible();
  await expect(page.getByRole('button', { name: 'Copy Generation', exact: true })).toBeVisible();
  await expectNoPageOverflow(page);
  await details.click();
  const file = page.waitForEvent('download');
  await page.getByRole('button', { name: 'Download counts.tsv', exact: true }).click();
  const result = await file;
  expect(result.suggestedFilename()).toBe('counts.tsv');
  const data = await readFile((await result.path())!);
  await expect(page.getByText('Sent to browser', { exact: true })).toBeVisible();
  await page.getByText('File details', { exact: true }).click();
  const batch = page.waitForEvent('download');
  await page.getByRole('button', { name: 'Download ZIP with manifest' }).click();
  const archive = await readResultZip(await batch);
  expect(archive.manifest).toMatchObject({
    run_id: run, generation_id: generation,
    files: [{ artifact_id: 'counts', size_bytes: data.length, sha256: sha(data) }],
  });
  expect([...archive.files.keys()]).toEqual([archive.manifest.files[0].path]);
  expect(archive.files.get(archive.manifest.files[0].path)).toEqual(data);
  const download = page.waitForEvent('download');
  await page.getByRole('button', { name: 'Download bundle.json' }).click();
  const manifest = await download;
  expect(manifest.suggestedFilename()).toBe(generation + '.bundle.json');
  const bytes = await readFile((await manifest.path())!);
  const dir = info.outputPath('generation');
  await cp(join(site.bundleRoot, 'runs', run, 'generations', generation), dir, { recursive: true });
  expect(data).toEqual(await readFile(join(dir, 'results', 'counts.tsv')));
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
  const receipt = execFileSync(site.binary, ['bundle', 'verify', '.', '--manifest-sha256', digest, '--json'], { cwd: dir, env: {} });
  expect(JSON.parse(receipt.toString())).toEqual({
    ok: true, run_id: run, attempt_id: attempt, generation_id: generation, manifest_sha256: digest, issues: [],
  });
  const offline = execFileSync(site.binary, ['bundle', 'verify', '.', '--json'], { cwd: dir, env: {} });
  expect(JSON.parse(offline.toString())).toMatchObject({ ok: true, generation_id: generation, issues: [] });
});

test.describe('Synthetic native signals', () => {
  test.use({ packSet: 'signals' });

  test('sample and all-BigWig ZIPs match the sealed files for the selected generation', { tag: '@handoff' }, async ({ page, site }) => {
    const { run, generation } = await publish(page, site, rows.slice(0, 2));
    await page.getByRole('link', { name: 'Results', exact: true }).click();
    await expect(page.getByLabel('Current handoff')).toContainText('delivery · Ready');
    await expect(page.getByText('Ready for handoff')).toBeVisible();
    const files = page.getByRole('region', { name: 'Result files' });
    await files.getByRole('checkbox', { name: 'Select Sample · S002' }).check();
    await files.getByLabel('Search result files').fill('S002');
    const results = join(site.bundleRoot, 'runs', run, 'generations', generation, 'results');
    const first = await readFile(join(results, 's000001/coverage.bw'));
    const second = await readFile(join(results, 's000002/coverage.bw'));
    expect(first).not.toEqual(second);
    const save = async (name: RegExp) => {
      const pending = page.waitForEvent('download');
      await files.getByRole('button', { name }).click();
      const archive = await readResultZip(await pending);
      expect(archive.manifest).toMatchObject({ run_id: run, generation_id: generation });
      return archive;
    };
    const all = await save(/Download all BigWig · 2/);
    expect(all.manifest.files).toMatchObject([
      { artifact_id: 'signal.s000001', sample_id: 'S001', sha256: sha(first) },
      { artifact_id: 'signal.s000002', sample_id: 'S002', sha256: sha(second) },
    ]);
    expect(all.files).toEqual(new Map([
      ['samples/S001/coverage.bw', first], ['samples/S002/coverage.bw', second],
    ]));
    const picked = await save(/Download selected ZIP/);
    expect(picked.files).toEqual(new Map([['samples/S002/coverage.bw', second]]));
    expect(picked.manifest.files).toMatchObject([
      { artifact_id: 'signal.s000002', sample_id: 'S002', sha256: sha(second) },
    ]);
  });
});

test.describe('Two active workflows', () => {
  test.use({ packSet: 'pair' });

  test('catalog and search reopen the right version after the first save', { tag: '@packs' }, async ({ page, site }) => {
    const nav = page.getByRole('navigation', { name: 'Workspace' });
    const first = page.getByRole('article').filter({ hasText: 'v1.0.0' });
    const second = page.getByRole('article').filter({ hasText: 'v2.0.0' });
    const search = page.getByRole('button', { name: 'Search workspace' });
    const writes: string[] = [];
    page.on('request', request => {
      if (request.method() !== 'GET') writes.push(request.method() + ' ' + request.url());
    });
    const save = async (sample: string, fragments: string) => {
      await expect(page.getByRole('heading', { name: '0 records' })).toBeVisible();
      await page.getByRole('button', { name: 'Import TSV' }).click();
      await page.getByLabel('Table with header').fill(`sample\tfragments\n${sample}\t${fragments}`);
      const saved = page.waitForResponse(r => r.request().method() === 'PUT' && r.url().endsWith('/intake-draft'));
      await page.getByRole('button', { name: 'Append records' }).click();
      await expect(page.getByText('Draft saved · revision 1')).toBeVisible();
      return (await (await saved).json()).draft_id;
    };
    const review = async (sample: string, fragments: string) => {
      await expect(page.getByText('Draft saved · revision 1')).toBeVisible();
      await page.getByRole('button', { name: 'Review', exact: true }).click();
      const preview = page.getByRole('region', { name: 'Submission preview' });
      await expect(preview.getByRole('row')).toHaveCount(2);
      await expect(preview.getByRole('cell', { name: sample, exact: true })).toBeVisible();
      await expect(preview.getByRole('cell', { name: fragments, exact: true })).toBeVisible();
      await expect(page.getByRole('button', { name: 'Prepare run' })).toBeEnabled();
      await expect(page.getByText('Checked input details')).toHaveCount(0);
    };

    const start = first.getByRole('link', { name: 'New Run' });
    await expect(start).toHaveAttribute('href', '/workflows/browser-count/new-run');
    await start.click();
    const alpha = await save('Alpha', '17');
    await search.click();
    await expect(page.getByRole('button', { name: /browser-count · Ready · v1\.0\.0/ })).toBeVisible();
    await page.getByRole('button', { name: /second-count · Ready · v2\.0\.0/ }).click();
    await expect(page).toHaveURL(/\/workflows\/second-count$/);
    await page.getByRole('link', { name: 'New Run', exact: true }).click();
    const beta = await save('Beta', '42');
    expect(beta).not.toBe(alpha);
    await nav.getByRole('link', { name: 'Workflows', exact: true }).click();
    await expect(second.getByRole('link', { name: 'Resume Draft' })).toHaveAttribute('href', '/workflows/second-count/new-run');
    const resume = first.getByRole('link', { name: 'Resume Draft' });
    await expect(resume).toHaveAttribute('href', '/workflows/browser-count/new-run');
    await resume.click();
    await review('Alpha', '17');
    await search.click();
    const query = page.getByLabel('Search destinations');
    await query.fill('v2.0.0');
    await query.press('Enter');
    await expect(page).toHaveURL(/\/workflows\/second-count$/);
    await page.getByRole('link', { name: 'Resume Draft', exact: true }).click();
    await review('Beta', '42');
    expect(writes).toEqual(['PUT ' + draftURL(site), 'PUT ' + draftURL({ ...site, workflow: 'second-count' })]);
    expect((await (await page.request.get(site.origin + '/api/v1/runs')).json()).runs).toEqual([]);
    await nav.getByRole('link', { name: 'Workflows', exact: true }).click();
    await expect(page.getByRole('link', { name: 'Resume Draft', exact: true })).toHaveCount(2);
  });

  test('AgentDock replaces inputs only in the selected workflow', { tag: '@agent-dock' }, async ({ page, site }) => {
    const second = { ...site, workflow: 'second-count' };
    const read = async (target: Site) => (await page.request.get(draftURL(target))).json();
    await expect(page.getByRole('article')).toHaveCount(2);
    for (const [version, { workflow }] of [['v1.0.0', site], ['v2.0.0', second]] as const) {
      const entry = page.getByRole('article').filter({ hasText: version });
      await expect(entry.getByRole('link', { name: 'New Run' })).toHaveAttribute('href', '/workflows/' + workflow + '/new-run');
      await entry.getByText('Details and outputs').click();
      await expect(entry.getByText(workflow, { exact: true })).toBeVisible();
    }
    await openDraft(page, site, rows.slice(0, 2));
    const first = await read(site);
    const replacement = rows.slice(2, 3);
    await openDraft(page, second, replacement);
    const manual = await read(second);
    await openDraft(page, second, rows.slice(0, 2));
    const before = await read(second);
    expect(before.draft_id).not.toBe(first.draft_id);
    site.proposal.commands = [
      { type: 'remove_rows', row_ids: before.sample_rows.map((r: typeof rows[number]) => r.row_id) },
      { type: 'add_rows', rows: replacement },
    ];
    const button = (name: string) => page.getByRole('button', { name, exact: true });
    await button('Agent').click();
    await page.getByLabel('Request', { exact: true }).fill('Replace the input batch');
    await button('Send metadata-only request').click();
    await expect(page.getByLabel('Draft Patch Card')).toContainText('S003');
    expect(await read(second)).toEqual(before);
    await button('Apply all to draft').click();
    await expect(page.getByText(/Draft updated/)).toBeVisible();
    const approved = await read(second);
    expect(approved.revision).toBe(before.revision + 1);
    for (const key of ['sample_rows', 'config', 'options', 'reference_profile_revision_id']) {
      expect(approved[key]).toEqual(manual[key]);
    }
    expect(await read(site)).toEqual(first);
    expect(site.calls).toEqual([{ cookie: false, authorization: false }]);
  });
});

test('AgentDock rejects or applies both reviewed rows in one CAS', { tag: '@agent-dock' }, async ({ page, site }) => {
  await page.setViewportSize({ width: 390, height: 844 });
  const revision = await openDraft(page, site);
  await expectNoPageOverflow(page);
  await expect(page.getByRole('dialog', { name: 'AgentDock' })).toHaveCount(0);
  expect(site.calls).toHaveLength(0);
  const url = draftURL(site);
  const writes: string[] = [];
  page.on('request', r => { if (r.method() === 'PUT' && r.url() === url) writes.push(r.method()); });
  await page.getByRole('button', { name: 'Agent', exact: true }).click();
  const propose = async () => {
    await page.getByLabel('Request', { exact: true }).fill('Review two sample labels');
    await page.getByRole('button', { name: 'Send metadata-only request' }).click();
    const diff = page.getByLabel('Draft Patch Card');
    await diff.getByText('2 changes in order').click();
    for (const [i, original] of ['S001', 'S002'].entries()) {
      const row = diff.getByRole('row').filter({ hasText: 'row-' + original + '.sample' });
      await expect(row.getByRole('cell').nth(1)).toContainText(original);
      await expect(row.getByRole('cell').nth(2)).toContainText('Revised' + i);
    }
  };
  await propose();
  await expectNoPageOverflow(page);
  await page.getByRole('button', { name: 'row-S002.sample', exact: true }).click();
  await expect(page.locator('[data-cell="row-S002:sample"]')).toBeFocused();
  await page.getByRole('button', { name: 'Back to review' }).click();
  await page.getByRole('button', { name: 'Reject all' }).click();
  await expect(page.getByLabel('Draft Patch Card')).toHaveCount(0);
  expect((await (await page.request.get(url)).json()).revision).toBe(revision);
  expect(writes).toHaveLength(0);
  await propose();
  await page.getByRole('button', { name: 'Apply all to draft' }).click();
  await expect(page.getByText(/Draft updated/)).toBeVisible();
  const saved = await (await page.request.get(url)).json();
  expect(saved.revision).toBe(revision + 1);
  expect(saved.sample_rows.slice(0, 2).map((r: typeof rows[number]) => r.cells.sample)).toEqual(['Revised0', 'Revised1']);
  expect(writes).toHaveLength(1);
  expect(site.calls).toEqual(Array(2).fill({ cookie: false, authorization: false }));
});

test('AgentDock shows each added and removed record before one conditional write', { tag: '@agent-dock' }, async ({ page, site }) => {
  await page.setViewportSize({ width: 390, height: 844 });
  const revision = await openDraft(page, site, rows.slice(0, 3));
  const url = draftURL(site);
  let writes = 0;
  page.on('request', r => { if (r.method() === 'PUT' && r.url() === url) writes++; });
  const button = (name: string) => page.getByRole('button', { name, exact: true });
  await button('Agent').click();
  const propose = async (commands: object[]) => {
    site.proposal.commands = commands;
    await page.getByLabel('Request', { exact: true }).fill('Review changes to the table');
    await button('Send metadata-only request').click();
    await expect(button('Reject all')).toBeVisible();
  };
  const card = page.getByLabel('Draft Patch Card');
  const remove = { type: 'remove_rows', row_ids: ['row-S001', 'row-S002'] };
  const edit = (row_id: string) => ({ type: 'set_cell', row_id, column: 'fragments', value: '27' });
  const commands = [remove, { type: 'add_rows', rows: rows.slice(3, 5) }, edit('row-S004'), edit('row-S003')];
  await propose(commands);
  await expect(card.getByText('3 records after applying')).toBeVisible();
  for (const text of ['2 removed', '2 added', '2 edits']) await expect(card.getByText(text)).toBeVisible();
  const outcomes = card.getByLabel('Final records');
  const added = outcomes.getByRole('listitem').filter({ hasText: 'row-S004' });
  await expect(added).toContainText('fragments 27');
  await expect(added.getByRole('button')).toHaveCount(0);
  await expect(outcomes.getByRole('button', { name: 'Locate row-S003.fragments' })).toBeVisible();
  const actions = [button('Reject all'), button('Apply all to draft')];
  for (const action of actions) await expect(action).toBeInViewport({ ratio: 1 });
  const footerTop = await actions[1].evaluate(el => el.getBoundingClientRect().top);
  await card.getByText('6 changes in order').click();
  const changes = card.locator('tbody tr');
  await expect(changes).toHaveCount(6);
  for (const [index, sample] of ['S001', 'S002', 'S004', 'S005'].entries()) {
    const side = changes.nth(index).getByRole('cell').nth(index < 2 ? 1 : 2);
    await expect(side).toContainText(sample);
    await expect(side).toContainText('fragments');
  }
  await expect(changes.nth(4).getByRole('cell').nth(1)).toContainText('4');
  await expect(changes.nth(4).getByRole('button')).toHaveCount(0);
  await expect(changes.nth(5).getByRole('button', { name: 'row-S003.fragments' })).toBeVisible();
  await changes.last().scrollIntoViewIfNeeded();
  for (const action of actions) await expect(action).toBeInViewport({ ratio: 1 });
  expect(await actions[1].evaluate(el => el.getBoundingClientRect().top)).toBeCloseTo(footerTop, 0);
  await expectNoPageOverflow(page);
  await button('Reject all').click();
  await propose([remove, edit('row-S001')]);
  await expect(card.getByRole('alert')).toContainText('UNKNOWN_SAMPLE_TARGET');
  await expect(changes).toHaveCount(0);
  await expect(button('Apply all to draft')).toBeDisabled();
  await button('Reject all').click();
  expect(writes).toBe(0);
  await page.setViewportSize({ width: 1440, height: 900 });
  await propose(commands);
  for (const action of actions) await expect(action).toBeInViewport({ ratio: 1 });
  await button('Apply all to draft').click();
  await expect(page.getByText(/Draft updated/)).toBeVisible();
  const saved = await (await page.request.get(url)).json();
  expect(saved.revision).toBe(revision + 1);
  expect(saved.sample_rows.map((r: typeof rows[number]) => r.cells)).toEqual([
    { sample: 'S003', fragments: '27' }, { sample: 'S004', fragments: '27' }, { sample: 'S005', fragments: '5' },
  ]);
  expect(writes).toBe(1);
});

test('AgentDock checks identifiers and every intermediate value before preview', { tag: '@agent-dock' }, async ({ page, site }) => {
  const revision = await openDraft(page, site, rows.slice(0, 2));
  const url = draftURL(site);
  let writes = 0;
  page.on('request', request => { if (request.method() === 'PUT' && request.url() === url) writes++; });
  const button = (name: string) => page.getByRole('button', { name, exact: true });
  const edit = (value: string) => ({ type: 'set_cell', row_id: 'row-S001', column: 'sample', value });
  await button('Agent').click();
  const card = page.getByLabel('Draft Patch Card');
  for (const fields of [
    { commands: [edit('界'.repeat(1365) + 'ab'), edit('Final')] },
    { proposal_id: '' },
    { agent_id: 'invalid name' },
  ]) {
    Object.assign(site.proposal, { commands: undefined, proposal_id: undefined, agent_id: undefined }, fields);
    await page.getByLabel('Request', { exact: true }).fill('Review these changes');
    await button('Send metadata-only request').click();
    await expect(button('Reject all')).toBeVisible();
    await expect(button('Apply all to draft')).toBeDisabled();
    await expect(card.getByRole('alert')).toBeVisible();
    await expect(card.getByRole('row')).toHaveCount(0);
    await button('Reject all').click();
  }
  expect(writes).toBe(0);
  expect((await (await page.request.get(url)).json()).revision).toBe(revision);
});

test.describe('Per-record reference selection', () => {
  test.use({ packSet: 'references' });

  test('Choose a second-page revision for one row and edit it manually', { tag: '@packs' }, async ({ page, site }) => {
    const second = { ...site, workflow: 'second-count' };
    const samples = rows.slice(0, 2).map(row => ({ ...row, cells: { ...row.cells, reference_id: 'rev-001' } }));
    const read = async () => (await page.request.get(draftURL(second))).json();
    const requests: string[] = [];
    page.on('request', req => {
      if (req.url().includes('/reference-profiles')) requests.push(req.url());
    });
    const revision = await openDraft(page, second, samples);
    const button = (name: string) => page.getByRole('button', { name, exact: true });
    const ref = page.getByRole('textbox', { name: /S002.*reference/i });
    await ref.click();
    expect(requests).toHaveLength(0);
    await button('Choose reference').click();
    const picker = page.getByRole('region', { name: 'Reference for record 2' });
    await expect(picker.getByText('rev-001', { exact: true })).toBeVisible();
    await picker.getByRole('button', { name: 'Cancel' }).click();
    expect((await read()).revision).toBe(revision);
    await ref.press('Alt+ArrowDown');
    await picker.getByRole('searchbox').fill('rev-101');
    await picker.getByRole('button', { name: 'Load more' }).click();
    await page.setViewportSize({ width: 390, height: 844 });
    await expectNoPageOverflow(page);
    await button('Use revision rev-101').click();
    await expect(picker).toHaveCount(0);
    await expect(ref).toHaveValue('rev-101');
    await expect.poll(async () => (await read()).revision).toBe(revision + 1);
    expect((await read()).sample_rows).toEqual([samples[0], { ...samples[1], cells: { ...samples[1].cells, reference_id: 'rev-101' } }]);
    await ref.fill('rev-001');
    await expect.poll(async () => (await read()).sample_rows).toEqual(samples);
  });
});
