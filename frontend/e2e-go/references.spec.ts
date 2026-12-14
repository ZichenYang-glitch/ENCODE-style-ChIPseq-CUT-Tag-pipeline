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
