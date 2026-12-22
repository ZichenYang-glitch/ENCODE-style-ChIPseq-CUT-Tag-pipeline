import { randomUUID } from 'node:crypto';
import { readFile, writeFile } from 'node:fs/promises';
import { join } from 'node:path';
import { expect } from '@playwright/test';
import { test } from './site';

test('reuse one saved sample from the selected run without replacing or submitting', { tag: '@author' }, async ({ page, site, browser }, info) => {
  const base = site.origin + '/api/v1/';
  const url = base + 'workflows/' + site.workflow + '/intake-draft';
  const author = site.origin + '/workflows/' + site.workflow + '/new-run';
  const button = (name: string) => page.getByRole('button', { name, exact: true });
  const read = async () => (await page.request.get(url)).json();
  const csrf = (await page.context().cookies()).find(c => c.name === 'helixweave_csrf');
  const headers = { Origin: site.origin, 'X-CSRF-Token': csrf!.value };
  async function save(sample: string, fragments: string) {
    const draft = await read();
    await expect(await page.request.put(url, { headers, data: {
      draft_id: draft.draft_id, base_revision: draft.revision, contract_sha256: draft.contract_sha256,
      config: {}, options: {}, sample_rows: [{ row_id: 'first', cells: { sample, fragments } }],
    } })).toBeOK();
    await page.goto(author);
    await expect(page.getByTestId('author-workbench')).toBeVisible();
  }
  async function prepare() {
    await button('Review').click();
    await button('Prepare run').click();
    await page.waitForURL('**/runs/*?view=evidence');
    return new URL(page.url()).pathname.split('/').pop()!;
  }
  await page.goto(author);
  await button('Import TSV').click();
  const dialog = page.getByRole('dialog');
  await dialog.getByLabel('Table with header').fill('Lab ID\tCount\tComment\nCedar\t127\tignored');
  await dialog.getByLabel('Map Lab ID').selectOption('field:sample');
  await dialog.getByLabel('Map Count').selectOption('field:fragments');
  await dialog.getByLabel('Map Comment').selectOption('ignore');
  await page.screenshot({ path: info.outputPath('mapping.png') });
  const imported = page.waitForResponse(r => r.url() === url && r.request().method() === 'PUT');
  await button('Append records').click();
  expect((await imported).status()).toBe(200);
  const [source] = (await read()).sample_rows;
  expect(source.cells).toEqual({ sample: 'Cedar', fragments: '127' });
  const annotations = { display_name: 'Maple', source_id: '0007', batch_id: '001', condition: 'Group A' };
  await button('Sample details').click();
  await dialog.getByLabel('Record 1 Display name').fill(annotations.display_name);
  await dialog.getByLabel('Record 1 Source ID').fill(annotations.source_id);
  await dialog.getByLabel('Record 1 Batch ID').fill(annotations.batch_id);
  await dialog.getByLabel('Record 1 Condition').fill(annotations.condition);
  const annotated = page.waitForResponse(r => r.url() === url && r.request().method() === 'PUT');
  await button('Apply details').click();
  expect((await annotated).status()).toBe(200);
  await page.reload();
  await expect(page.getByText('Maple', { exact: true })).toBeVisible();
  expect((await read()).sample_rows).toEqual([{ ...source, annotations }]);
  await button('Reuse samples').click();
  await expect(dialog.getByText(/No previous runs/)).toBeVisible();
  await expect(dialog.getByText(/Current draft · Row 1/)).toBeVisible();
  await button('Cancel').click();
  const first = await prepare();
  await save('Cedar', '251');
  const second = await prepare();
  await save('Willow', '85');
  const before = await read();
  const writes: string[] = [];
  page.on('request', request => {
    if (request.method() !== 'GET' && !request.url().endsWith('/intake-scans')) writes.push(request.method() + ' ' + request.url());
  });
  await button('Reuse samples').click();
  const search = dialog.getByRole('searchbox');
  await search.fill('maple');
  await expect(dialog.getByRole('checkbox', { name: /Maple.*Cedar.*0007/ })).toHaveCount(1);
  await search.fill('251');
  await expect(dialog.getByRole('checkbox')).toHaveCount(1);
  const disclosure = dialog.locator('summary');
  await expect(dialog.getByText(second, { exact: true })).toBeHidden();
  await disclosure.click();
  await expect(dialog.getByText(second, { exact: true })).toBeVisible();
  await disclosure.click();
  await search.fill('cedar');
  await expect(dialog.getByRole('checkbox')).toHaveCount(2);
  await page.setViewportSize({ width: 390, height: 844 });
  const chosen = page.getByRole('checkbox', { name: /Cedar.*127/ });
  const row = dialog.getByRole('listitem').filter({ has: chosen });
  await row.locator('summary').click();
  await expect(row.getByText(first, { exact: true })).toBeVisible();
  await expect(chosen).not.toBeChecked();
  await row.locator('summary').click();
  await chosen.check();
  expect(await dialog.evaluate(el => el.scrollWidth - el.clientWidth)).toBe(0);
  await page.screenshot({ path: info.outputPath('sources.png') });
  await page.setViewportSize({ width: 1440, height: 900 });
  await expect(button('Review selection')).toBeEnabled();
  await page.screenshot({ path: info.outputPath('reuse-desktop.png') });
  await button('Review selection').click();
  await expect(dialog.getByText(/Append 1 to the draft. Keep 1 existing record/)).toBeVisible();
  await disclosure.click();
  await expect(dialog.getByText(first, { exact: true })).toBeVisible();
  expect(await read()).toEqual(before);
  expect(writes).toEqual([]);
  const saved = page.waitForResponse(r => r.url() === url && r.request().method() === 'PUT');
  await button('Confirm and append').click();
  expect((await saved).status()).toBe(200);
  const after = await read();
  expect(after.revision).toBe(before.revision + 1);
  expect(after.sample_rows).toEqual([before.sample_rows[0], { row_id: expect.any(String), cells: { sample: 'Cedar', fragments: '127' }, annotations }]);
  expect(after.sample_rows[1].row_id).not.toBe(source.row_id);
  expect(writes).toEqual(['PUT ' + url]);
  await expect(page.getByText(/2 distinct samples · 2 records/).first()).toBeVisible();
  await page.screenshot({ path: info.outputPath('appended.png') });
  const scan = base + 'intake-scans';
  const binding = (d: typeof after) => ({ draft_id: d.draft_id, base_revision: d.revision, contract_sha256: d.contract_sha256 });
  const again = await page.request.post(scan, { headers, data: { ...binding(after), sample_query: '127' } });
  expect((await again.json()).saved_samples.map((item: { run_id: string | null }) => item.run_id)).toEqual([null, first]);

  const member = { username: 'colleague', password: randomUUID() };
  await expect(await page.request.post(base + 'auth/accounts', { headers, data: member })).toBeOK();
  const other = await browser.newContext();
  try {
    await expect(await other.request.post(base + 'auth/login', { headers: { Origin: site.origin }, data: member })).toBeOK();
    const token = (await other.cookies()).find(c => c.name === 'helixweave_csrf');
    const otherHeaders = { Origin: site.origin, 'X-CSRF-Token': token!.value };
    const own = await (await other.request.get(url)).json();
    const response = await other.request.post(scan, { headers: otherHeaders, data: { ...binding(own), sample_query: '' } });
    await expect(response).toBeOK();
    expect(await response.json()).toMatchObject({ saved_samples: [], has_runs: false });
    const denied = await other.request.post(scan, { headers: otherHeaders, data: { ...binding(own), sample_run_id: first, records: [1] } });
    expect(denied.status()).toBe(422);
  } finally {
    await other.close();
  }
});

test.describe('paired records', () => {
  test.use({ packSet: 'native' });
  test('checks saved files again and confirms a fresh binding only for the selected row', { tag: '@author' }, async ({ page, site }, info) => {
    const api = site.origin + '/api/v1/';
    const workflow = api + 'workflows/' + site.workflow + '/';
    const url = workflow + 'intake-draft';
    const headers = {
      Origin: site.origin,
      'X-CSRF-Token': (await page.context().cookies()).find(c => c.name === 'helixweave_csrf')!.value,
    };
    const get = async () => (await page.request.get(url)).json();
    const draft = await get();
    const base = { draft_id: draft.draft_id, base_revision: draft.revision, contract_sha256: draft.contract_sha256 };
    const scan = await page.request.post(api + 'intake-scans', { headers, data: { ...base, root_id: 'intake' } });
    const { proposal_id, proposal_digest } = (await scan.json()).pairing_proposal;
    const [fixture] = JSON.parse(await readFile('../packs/hitrac-preprocess/fixtures/conformance.json', 'utf8'));
    const input = { config: fixture.inputs.config, options: {} };
    const save = await page.request.put(url, { headers, data: {
      ...base, ...input, sample_rows: [], commands: [{ type: 'apply_pairing', pairing_proposal_id: proposal_id, proposal_digest }],
    } });
    await expect(save).toBeOK();
    const paired = await save.json();
    const annotations = { display_name: 'Amber', cell_type: 'Group B', experiment_type: 'Pilot' };
    const edit = await page.request.put(url, { headers, data: {
      ...base, ...input, base_revision: paired.revision,
      sample_rows: paired.sample_rows.map((row: object, index: number) => index === 1 ? { ...row, annotations } : row),
    } });
    await expect(edit).toBeOK();
    const { revision, sample_rows, pairing_confirmation } = await edit.json();
    expect(pairing_confirmation).toEqual(paired.pairing_confirmation);
    const issue = await page.request.post(workflow + 'validate', { headers, data: {
      ...base, ...input, mode: 'issue_snapshot', base_revision: revision, samples: sample_rows.map((r: { cells: object }) => r.cells),
    } });
    const { snapshot_id, snapshot_sha256 } = await issue.json();
    await expect(await page.request.post(workflow + 'runs', { headers, data: { snapshot_id, snapshot_sha256, create_key: 'paired' } })).toBeOK();
    await expect(await page.request.put(url, { headers, data: {
      ...base, ...input, base_revision: revision, sample_rows: [],
    } })).toBeOK();

    // This file is a temporary copy owned by the synthetic browser fixture.
    await writeFile(join(site.bundleRoot, '..', 'intake', sample_rows[0].cells.sample_id + '_R1.fastq.gz'), 'changed');
    await page.goto(site.origin + '/workflows/' + site.workflow + '/new-run');
    await page.getByRole('button', { name: 'Reuse samples' }).click();
    const dialog = page.getByRole('dialog');
    await expect(dialog.getByText(/File unavailable or changed/)).toBeVisible();
    await expect(dialog.getByRole('checkbox', { name: /Row 1/ })).toBeDisabled();
    await dialog.getByRole('checkbox', { name: /Amber.*Row 2/ }).check();
    await page.screenshot({ path: info.outputPath('pairing.png') });
    await dialog.getByText('Review selection').click();
    await expect(dialog.getByText('Confirm new file bindings with this append.')).toBeVisible();
    expect((await get()).sample_rows).toEqual([]);
    await dialog.getByText('Confirm and append').click();
    await expect(dialog).toBeHidden();
    const result = await get();
    expect(result.sample_rows).toHaveLength(1);
    expect(result.sample_rows[0].cells.sample_id).toBe(sample_rows[1].cells.sample_id);
    expect(result.sample_rows[0].annotations).toEqual(annotations);
    expect(result.sample_rows[0].cells.fastq_1).not.toBe(sample_rows[1].cells.fastq_1);
    expect(result.intake.bindings).toHaveLength(2);
    expect(result.pairing_confirmation.pairing_proposal_id).not.toBe(proposal_id);
  });
});
