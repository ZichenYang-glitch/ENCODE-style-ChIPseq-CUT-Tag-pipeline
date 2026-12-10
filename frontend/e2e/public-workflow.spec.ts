import { expect, test } from '@playwright/test';

test('public workflow details hide chat and issue actions @desktop', async ({ page }) => {
  const requests: string[] = [];
  page.on('request', (request) => {
    if (request.method() === 'POST' && request.url().endsWith('/agent/chat')) {
      requests.push(request.url());
    }
  });
  const session = await page.request.get('/api/v1/auth/session');
  expect(await session.json()).toMatchObject({ authenticated: true, peri_enabled: false });
  await page.goto('/workflows/encode-style-chipseq-cuttag-atac-mnase');
  await page.getByText('Advanced validation tools', { exact: true }).click();
  await expect(page.getByText('Assistant tools (read only)', { exact: true })).toHaveCount(0);
  await expect(page.getByRole('textbox', { name: 'Agent message input' })).toHaveCount(0);
  await page.goto('/workflows/missing-workflow');
  await expect(page.getByText('Workflow not found', { exact: true }).first()).toBeVisible();
  await expect(page.getByRole('button', { name: /ask agent/i })).toHaveCount(0);
  expect(requests).toEqual([]);
});
