import { execFileSync } from 'node:child_process';
import { cp, readFile } from 'node:fs/promises';
import { join } from 'node:path';
import { expect, type Page } from '@playwright/test';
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
  await page.getByRole('button', { name: 'Collapse sidebar' }).click();
  await expect(page.locator('#rail')).toHaveCSS('width', '56px');
  await page.getByRole('button', { name: 'Expand sidebar' }).click();
  await expect(page.locator('#rail')).toHaveCSS('width', '220px');
  await page.setViewportSize({ width: 390, height: 844 });
  await page.getByRole('button', { name: 'Open navigation' }).click();
  await page.getByRole('dialog').getByRole('link', { name: 'Sample fragment count' }).click();
  await expect(page.getByTestId('author-workbench')).toBeVisible();
  await expect(page.locator('html')).toHaveAttribute('data-theme', 'dark-room');
  await expectNoPageOverflow(page);
});

test('author validates the full 96-row draft and issues a snapshot', { tag: '@author' }, async ({ page, site }) => {
  await page.getByRole('link', { name: 'New Run', exact: true }).click();
  await expect(page.getByRole('button', { name: 'Inputs', exact: true })).toBeVisible();
  await expect(page.getByRole('heading', { name: '0 records' })).toBeVisible();
  await page.getByRole('button', { name: 'Import TSV' }).click();
  const table = page.getByLabel('Table with header');
  const append = page.getByRole('button', { name: 'Validate & append TSV' });
  await table.fill('sample\nS001');
  await append.click();
  await expect(page.getByRole('dialog').getByRole('alert')).toContainText('fragments');
  await table.fill(['fragments\tsample', ...rows.map(({ cells }) => cells.fragments + '\t' + cells.sample)].join('\n'));
  await append.click();
  await expect(page.getByRole('heading', { name: '96 distinct samples · 96 records' })).toBeVisible();
  await expect(page.getByText(/Draft saved · revision 1/)).toBeVisible();
  const saved = await (await page.request.get(draftURL(site))).json();
  expect(saved.sample_rows.map((row: typeof rows[number]) => row.cells)).toEqual(rows.map(row => row.cells));
  await page.getByRole('link', { name: 'Packs', exact: true }).click();
  await expect(page.getByTestId('pack-catalog')).toContainText('96 records');
  await page.getByRole('link', { name: 'Resume Draft' }).click();
  await expect(page.getByRole('heading', { name: '96 distinct samples · 96 records' })).toBeVisible();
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
  await page.getByRole('link', { name: 'Results' }).click();
  await expect(page.getByText('SHA-256 Verified')).toBeVisible();
  await expect(page.getByLabel('Generation pin · never auto-fallback')).toHaveValue(generation);
  await expect(page.getByRole('link', { name: `${site.workflow} · ${run} · succeeded` })).toBeVisible();
  await page.setViewportSize({ width: 390, height: 844 });
  await expectNoPageOverflow(page);
  const file = page.waitForEvent('download');
  await page.getByRole('button', { name: 'Download counts.tsv', exact: true }).click();
  const result = await file;
  expect(result.suggestedFilename()).toBe('counts.tsv');
  const data = await readFile((await result.path())!);
  await expect(page.getByText('Sent to browser', { exact: true })).toBeVisible();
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
  const offline = execFileSync(site.binary, ['bundle', 'verify', '.', '--json'], { cwd: dir, env: {} });
  expect(JSON.parse(offline.toString())).toMatchObject({ ok: true, generation_id: generation, issues: [] });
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
    for (const [i, original] of ['S001', 'S002'].entries()) {
      const row = diff.getByRole('row').filter({ hasText: 'row-' + original + '.sample' });
      await expect(row.getByRole('cell').nth(1)).toContainText(original);
      await expect(row.getByRole('cell').nth(2)).toContainText('Revised' + i);
    }
  };
  await propose();
  await expectNoPageOverflow(page);
  await page.getByRole('button', { name: 'row-S002.sample' }).click();
  await expect(page.locator('[data-cell="row-S002:sample"]')).toBeFocused();
  await page.getByRole('button', { name: 'Back to review' }).click();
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
  await expectNoPageOverflow(page);
  await button('Reject all').click();
  await propose([remove, edit('row-S001')]);
  await expect(card.getByRole('alert')).toContainText('UNKNOWN_SAMPLE_TARGET');
  await expect(changes).toHaveCount(0);
  await expect(button('Apply whole patch via CAS')).toBeDisabled();
  await button('Reject all').click();
  expect(writes).toBe(0);
  await propose(commands);
  await button('Apply whole patch via CAS').click();
  await expect(page.getByText(/One conditional draft PUT completed/)).toBeVisible();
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
    await expect(button('Apply whole patch via CAS')).toBeDisabled();
    await expect(card.getByRole('alert')).toBeVisible();
    await expect(card.getByRole('row')).toHaveCount(0);
    await button('Reject all').click();
  }
  expect(writes).toBe(0);
  expect((await (await page.request.get(url)).json()).revision).toBe(revision);
});
