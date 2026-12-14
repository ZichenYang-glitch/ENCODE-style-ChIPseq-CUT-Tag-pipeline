import { expect } from '@playwright/test';
import { test } from './site';

test.use({ packSet: 'references' });

test('Find a revision on the next page within the selected workflow', { tag: '@packs' }, async ({ page, site }) => {
  const requests: string[] = [];
  page.on('request', req => {
    if (req.url().includes('/reference-profiles')) requests.push(req.url());
  });
  const open = async (workflow: string) => {
    await page.goto(site.origin + '/workflows/' + workflow);
    await page.getByText('Compatible references', { exact: true }).click();
    await expect(page.getByText('rev-001', { exact: true })).toBeVisible();
  };
  const filter = page.getByRole('searchbox', { name: 'Filter loaded references' });
  const button = (name: string) => page.getByRole('button', { name, exact: true });
  const draft = async () => (await page.request.get(site.origin + '/api/v1/workflows/second-count/intake-draft')).json();
  const before = await draft();
  await page.context().grantPermissions(['clipboard-write', 'clipboard-read'], { origin: site.origin });
  await open('second-count');
  await filter.fill('REV-101');
  await expect(page.getByText(/No matches in loaded references/)).toBeVisible();
  expect(requests).toHaveLength(1);
  await button('Load more').click();
  await expect(page.getByRole('listitem').filter({ hasText: 'counter-data' })).toHaveCount(1);
  await page.setViewportSize({ width: 390, height: 844 });
  await button('Copy revision rev-101').click();
  await expect(page.getByText('Revision copied.')).toBeVisible();
  expect(await page.evaluate(() => navigator.clipboard.readText())).toBe('rev-101');
  expect(await page.evaluate(() => document.documentElement.scrollWidth - window.innerWidth)).toBeLessThanOrEqual(0);
  expect(requests).toHaveLength(2);
  expect(new URL(requests[1]).searchParams.get('cursor')).toBeTruthy();
  expect(await draft()).toEqual(before);

  await open(site.workflow);
  await expect(filter).toHaveValue('');
  await expect(button('Load more')).toHaveCount(0);
  await filter.fill('rev-101');
  await expect(page.getByText(/No matches in loaded references/)).toBeVisible();
  await expect(button('Copy revision rev-101')).toHaveCount(0);
  await button('Clear filter').click();
  await expect(button('Copy revision rev-001')).toBeVisible();
  expect(requests).toHaveLength(3);
});

test.describe('External draft proposals', () => {
  test.use({ tokenScopes: 'read,draft' });

  test('Review the actual commands and save once without the sidecar', { tag: '@agent-dock' }, async ({ page, site }) => {
    const workflow = site.origin + '/workflows/second-count';
    const url = site.origin + '/api/v1/workflows/second-count/intake-draft';
    const read = async () => (await page.request.get(url)).json();
    const before = await read();
    const row = { row_id: 'new', cells: { sample: 'New', fragments: '7', reference_id: 'rev-101' } };
    // Same bearer request as propose_intake_draft, independent of browser cookies.
    const response = await fetch(url, {
      method: 'PUT',
      headers: { Authorization: 'Bearer ' + site.token, 'Content-Type': 'application/json' },
      body: JSON.stringify({
        schema_version: 'intake-patch-v1', proposal_id: 'replace-batch', agent_id: 'external',
        draft_id: before.draft_id, base_revision: before.revision, contract_sha256: before.contract_sha256,
        commands: [{ type: 'add_rows', rows: [row] }],
      }),
    });
    expect(response.status).toBe(200);
    const result = await response.json();
    expect(result.requires_human_approval).toBe(true);
    expect(result.preview.sample_rows).toEqual([row]);
    await page.goto(workflow + '/new-run');
    const button = (name: string) => page.getByRole('button', { name, exact: true });
    const preview = async (input: unknown) => {
      await button('Import proposal').click();
      await page.getByLabel('Proposal JSON').fill(JSON.stringify(input));
      await button('Preview changes').click();
    };
    const dialog = page.getByRole('dialog');
    await preview({ ...result, requires_human_approval: false });
    await expect(dialog.getByRole('alert')).toContainText('human approval');
    await button('Cancel').click();
    await preview({ ...result, preview: { sample_rows: ['forged'] } });
    await expect(dialog).toContainText('rev-101');
    await expect(dialog).not.toContainText('forged');
    await button('Reject all').click();
    await preview({ ...result.proposal, draft_id: 'wrong-draft' });
    await expect(button('Apply all to draft')).toBeDisabled();
    await button('Reject all').click();
    await page.setViewportSize({ width: 390, height: 844 });
    await button('Import proposal').click();
    const writes: string[] = [];
    page.on('request', req => {
      if (['POST', 'PUT', 'PATCH'].includes(req.method())) writes.push(req.url());
    });
    const json = JSON.stringify(result);
    await page.getByLabel('Choose proposal file', { exact: true }).setInputFiles({
      name: 'proposal.json', mimeType: 'application/json', buffer: Buffer.from(json),
    });
    await expect(page.getByLabel('Proposal JSON')).toHaveValue(json);
    expect(await dialog.evaluate(el => el.scrollWidth <= el.clientWidth)).toBe(true);
    await button('Preview changes').click();
    await expect(dialog).toContainText('rev-101');
    expect(writes).toEqual([]);
    expect(await read()).toEqual(before);
    await button('Apply all to draft').click();
    await expect(dialog).toHaveCount(0);
    const after = await read();
    expect(after.sample_rows).toEqual([row]);
    expect(after.revision).toBe(before.revision + 1);
    await preview(result.proposal);
    await expect(dialog.getByRole('alert')).toContainText('STALE_OR_INVALID_PATCH');
    await expect(button('Apply all to draft')).toBeDisabled();
    expect(await read()).toEqual(after);
    expect(site.calls).toHaveLength(0);
  });
});
