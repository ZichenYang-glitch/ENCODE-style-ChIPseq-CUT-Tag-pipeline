import { expect, test, type Page, type TestInfo } from '@playwright/test';
import { mkdirSync, readFileSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';
import { stringify } from 'yaml';

interface RuntimeManifest {
  workflowId: string;
  samplesPath: string;
  resultsConfig: Record<string, unknown>;
}

const runtimeRoot = process.env.ENCODE_PIPELINE_E2E_ROOT!;

function manifest(): RuntimeManifest {
  return JSON.parse(
    readFileSync(join(runtimeRoot, 'runtime.json'), 'utf8'),
  ) as RuntimeManifest;
}

async function expectNoHorizontalOverflow(page: Page) {
  await expect
    .poll(() =>
      page.evaluate(
        () =>
          document.documentElement.scrollWidth <=
          document.documentElement.clientWidth,
      ),
    )
    .toBe(true);
}

async function capture(
  page: Page,
  testInfo: TestInfo,
  name: string,
  width: number,
  height: number,
) {
  await page.setViewportSize({ width, height });
  await expectNoHorizontalOverflow(page);
  const screenshot = await page.screenshot({ fullPage: true });
  const screenshotDirectory = process.env.ENCODE_PIPELINE_E2E_SCREENSHOT_DIR;
  if (screenshotDirectory) {
    mkdirSync(screenshotDirectory, { recursive: true });
    writeFileSync(join(screenshotDirectory, `${name}.png`), screenshot);
  }
  await testInfo.attach(name, { body: screenshot, contentType: 'image/png' });
}

async function replaceCodeMirror(editor: ReturnType<Page['getByRole']>, text: string) {
  await editor.click();
  await editor.press('Control+A');
  await editor.press('Backspace');
  await editor.fill(text);
}

test('schema workbench preserves one draft across form YAML samples review and history @desktop', async ({
  page,
}, testInfo) => {
  const runtime = manifest();
  await page.goto(`/workflows/${runtime.workflowId}/new-run`);
  await expect(
    page.getByRole('heading', { name: 'Input workbench' }),
  ).toBeVisible();
  const referenceSelector = page.getByRole('combobox', {
    name: 'Reference profile',
  });
  await expect(referenceSelector).toBeEnabled();
  await expect(referenceSelector.locator('option')).toHaveCount(3);
  await expect(referenceSelector.locator('option').nth(1)).toContainText(
    'GRCh38 browser tiny — GRCh38 — Homo sapiens',
  );
  await expect(referenceSelector.locator('option').nth(2)).toContainText(
    'mm10 browser tiny — mm10 — Mus musculus',
  );
  const grch38RevisionId = await referenceSelector
    .locator('option')
    .nth(1)
    .getAttribute('value');
  const mm10RevisionId = await referenceSelector
    .locator('option')
    .nth(2)
    .getAttribute('value');
  expect(grch38RevisionId).toMatch(/^refpr_[0-9a-f]{32}$/);
  expect(mm10RevisionId).toMatch(/^refpr_[0-9a-f]{32}$/);
  await referenceSelector.selectOption(mm10RevisionId!);
  await expect(page.getByText('Mus musculus · mm10 · revision 1')).toBeVisible();
  await referenceSelector.selectOption(grch38RevisionId!);
  await expect(page.getByText('Homo sapiens · GRCh38 · revision 1')).toBeVisible();
  await expect(page.getByText(/Draft only/)).toBeVisible();
  await expect(page.getByText('Replicate analysis', { exact: true })).toBeVisible();
  await expect(page.getByText('ChIP-seq IDR', { exact: true })).toBeVisible();
  await expect(
    page.getByRole('checkbox', { name: 'Replicate analysis enabled' }),
  ).toBeChecked();
  await expect(
    page.getByRole('checkbox', { name: 'ChIP-seq IDR enabled' }),
  ).not.toBeChecked();
  await expect(page.locator('body')).not.toContainText(/stage4b|stage5/);
  await capture(
    page,
    testInfo,
    'input-workbench-config-desktop-1440x900',
    1440,
    900,
  );
  await capture(
    page,
    testInfo,
    'input-workbench-config-tablet-1024x768',
    1024,
    768,
  );
  await capture(
    page,
    testInfo,
    'input-workbench-config-mobile-390x844',
    390,
    844,
  );
  await capture(
    page,
    testInfo,
    'input-workbench-config-mobile-360x800',
    360,
    800,
  );
  await page.setViewportSize({ width: 1440, height: 900 });

  const threadsForm = page.getByRole('spinbutton', { name: /threads/i });
  await threadsForm.fill(String(Number.MAX_SAFE_INTEGER + 1));
  await expect(page.getByTestId('config-form-safety-issue')).toContainText(
    'cannot be represented safely as JSON',
  );
  await expect(threadsForm).toHaveValue('8');
  await page.getByRole('tab', { name: 'Review' }).click();
  await expect(page.getByTestId('draft-review-json')).toContainText(
    'preview is unavailable',
  );
  await page.getByRole('tab', { name: 'Config' }).click();
  await page.getByRole('button', { name: 'Use previous safe config' }).click();
  await expect(page.getByTestId('config-form-safety-issue')).toHaveCount(0);
  await expect(threadsForm).toHaveValue('8');

  await page.getByRole('button', { name: 'YAML mode' }).click();
  const yamlEditor = page.getByRole('textbox', { name: 'Advanced config YAML' });
  await expect(yamlEditor).toBeVisible();
  await expect(yamlEditor).toContainText('outdir: results');
  await replaceCodeMirror(
    yamlEditor,
    'advanced_browser_field: retained\noutdir: results\nthreads: 8\n',
  );
  await page.getByRole('button', { name: 'Form mode' }).click();
  await page.getByRole('spinbutton', { name: /threads/i }).fill('12');
  await page.getByRole('button', { name: 'YAML mode' }).click();
  await expect(yamlEditor).toContainText('advanced_browser_field: retained');
  await expect(yamlEditor).toContainText('threads: 12');

  await page.getByRole('tab', { name: 'Samples' }).click();
  await page.getByLabel('Import samples TSV').setInputFiles(runtime.samplesPath);
  const desktopTable = page.getByTestId('sample-desktop-table');
  await expect(desktopTable).toBeVisible();
  const sampleInput = desktopTable.getByLabel('Sample 1 sample');
  await expect(sampleInput).not.toHaveValue('');
  await sampleInput.fill('browser-edited-sample');
  await capture(
    page,
    testInfo,
    'input-workbench-samples-desktop-1440x900',
    1440,
    900,
  );
  await capture(
    page,
    testInfo,
    'input-workbench-samples-tablet-1024x768',
    1024,
    768,
  );

  await page.getByRole('tab', { name: 'Options' }).click();
  await expect(page.getByLabel(/strict_inputs/i)).toBeVisible();
  await page.getByRole('tab', { name: 'Review' }).click();
  await expect(page).toHaveURL(/step=review/);
  const review = page.getByTestId('draft-review-json');
  await expect(review).toContainText('advanced_browser_field');
  await expect(review).toContainText('browser-edited-sample');
  await expect(page.getByText(/structurally ready for backend validation/i)).toBeVisible();
  await expect(
    page.getByRole('button', { name: 'Validate current inputs' }),
  ).toBeEnabled();
  await expect(page.getByRole('button', { name: /Start run/i })).toHaveCount(0);

  await page.goBack();
  await expect(page.getByRole('tab', { name: 'Options' })).toHaveAttribute(
    'data-state',
    'active',
  );
  await page.goBack();
  await expect(page.getByRole('tab', { name: 'Samples' })).toHaveAttribute(
    'data-state',
    'active',
  );
  await expect(desktopTable.getByLabel('Sample 1 sample')).toHaveValue(
    'browser-edited-sample',
  );
  await page.goForward();
  await page.goForward();
  await expect(review).toContainText('browser-edited-sample');

  await page.getByRole('tab', { name: 'Config' }).click();
  await page.getByRole('button', { name: 'YAML mode' }).click();
  await replaceCodeMirror(
    yamlEditor,
    'threads: 8\nlast_known_good: must-not-leak\n',
  );
  await page.getByRole('tab', { name: 'Review' }).click();
  await expect(review).toContainText('last_known_good');
  await page.getByRole('tab', { name: 'Config' }).click();
  await page.getByRole('button', { name: 'YAML mode' }).click();
  await replaceCodeMirror(yamlEditor, 'threads: [');
  await page.goBack();
  await page.goBack();
  await expect(page.getByRole('tab', { name: 'Review' })).toHaveAttribute(
    'data-state',
    'active',
  );
  await expect(review).toContainText('preview is unavailable');
  await expect(review).not.toContainText('last_known_good');
  await page.goForward();
  await page.goForward();
  await replaceCodeMirror(
    yamlEditor,
    'threads: 8\nadvanced_browser_field: retained\n',
  );
  await page.getByRole('tab', { name: 'Review' }).click();

  await capture(page, testInfo, 'input-workbench-desktop-1440x900', 1440, 900);
  await capture(page, testInfo, 'input-workbench-tablet-1024x768', 1024, 768);

  await page.reload();
  await expect(page).toHaveURL(/step=review/);
  await expect(page.getByText(/Samples do not satisfy the adapter row schema/)).toBeVisible();
  await expect(review).not.toContainText('browser-edited-sample');
});

test('real workbench validates a server snapshot and creates one refresh-safe planned run @desktop', async ({
  page,
}) => {
  const runtime = manifest();
  await page.goto(`/workflows/${runtime.workflowId}/new-run`);
  await expect(
    page.getByRole('heading', { name: 'Input workbench' }),
  ).toBeVisible();
  const referenceSelector = page.getByRole('combobox', {
    name: 'Reference profile',
  });
  await expect(referenceSelector).toBeEnabled();
  const grch38RevisionId = await referenceSelector
    .locator('option')
    .filter({ hasText: 'GRCh38 browser tiny' })
    .getAttribute('value');
  expect(grch38RevisionId).toMatch(/^refpr_[0-9a-f]{32}$/);
  await referenceSelector.selectOption(grch38RevisionId!);
  await expect(referenceSelector).toHaveValue(grch38RevisionId!);

  await page.getByRole('button', { name: 'YAML mode' }).click();
  const yamlEditor = page.getByRole('textbox', { name: 'Advanced config YAML' });
  const reproducibility = { enabled: true, consensus: { min_replicates: '2' } };
  await replaceCodeMirror(yamlEditor, stringify({ ...runtime.resultsConfig, reproducibility }));
  await page.getByRole('tab', { name: 'Samples' }).click();
  await page.getByLabel('Import samples TSV').setInputFiles(runtime.samplesPath);
  await expect(page.getByTestId('sample-desktop-table')).toBeVisible();
  await page.getByRole('tab', { name: 'Review' }).click();
  await expect(page.getByText(/structurally ready for backend validation/i)).toBeVisible();

  await expect(page.getByTestId('draft-review-json')).not.toContainText(
    /stage4b|stage5/,
  );
  const validateRequestPromise = page.waitForRequest(
    (request) =>
      request.method() === 'POST' &&
      request.url().endsWith(`/api/v1/workflows/${runtime.workflowId}/validate`),
  );
  const validateResponsePromise = page.waitForResponse(
    (response) =>
      response.request().method() === 'POST' &&
      response.url().endsWith(`/api/v1/workflows/${runtime.workflowId}/validate`),
  );
  await page.getByRole('button', { name: 'Validate current inputs' }).click();
  const validateRequest = await validateRequestPromise;
  const validatePayload = validateRequest.postDataJSON() as {
    config: Record<string, unknown>;
    reference_profile_revision_id: string;
  };
  expect(validatePayload.config).toMatchObject({
    replicate_analysis: { enabled: false },
    chipseq_idr: { enabled: false },
    reproducibility,
  });
  expect(JSON.stringify(validatePayload.config)).not.toMatch(/stage4b|stage5/);
  expect(validatePayload.reference_profile_revision_id).toBe(grch38RevisionId);
  const validateResponse = await validateResponsePromise;
  expect(validateResponse.status()).toBe(200);
  const validation = (await validateResponse.json()) as {
    ok: boolean;
    snapshot: null | { snapshot_id: string; payload_digest: string };
    canonical_payload?: unknown;
  };
  expect(validation.ok).toBe(true);
  expect(validation.snapshot?.snapshot_id).toMatch(/^vsnap_[0-9a-f]{32}$/);
  expect(validation.snapshot?.payload_digest).toMatch(/^[0-9a-f]{64}$/);
  expect(validation).not.toHaveProperty('canonical_payload');
  await expect(page.getByText(/This exact draft can create one run/i)).toBeVisible();

  const mm10OptionValue = await referenceSelector
    .locator('option')
    .filter({ hasText: 'mm10 browser tiny' })
    .getAttribute('value');
  expect(mm10OptionValue).toMatch(/^refpr_[0-9a-f]{32}$/);
  await referenceSelector.selectOption(mm10OptionValue!);
  const mm10RevisionId = await referenceSelector.inputValue();
  expect(mm10RevisionId).toMatch(/^refpr_[0-9a-f]{32}$/);
  expect(mm10RevisionId).not.toBe(grch38RevisionId);
  await expect(
    page.getByRole('button', { name: 'Create run from validated inputs' }),
  ).toBeDisabled();
  const revalidateRequestPromise = page.waitForRequest(
    (request) =>
      request.method() === 'POST' &&
      request.url().endsWith(`/api/v1/workflows/${runtime.workflowId}/validate`),
  );
  const revalidateResponsePromise = page.waitForResponse(
    (response) =>
      response.request().method() === 'POST' &&
      response.url().endsWith(`/api/v1/workflows/${runtime.workflowId}/validate`),
  );
  await page.getByRole('button', { name: 'Validate current inputs' }).click();
  const revalidateRequest = await revalidateRequestPromise;
  expect(
    (revalidateRequest.postDataJSON() as {
      reference_profile_revision_id: string;
    }).reference_profile_revision_id,
  ).toBe(mm10RevisionId);
  const revalidateResponse = await revalidateResponsePromise;
  expect(revalidateResponse.status()).toBe(200);
  const revalidation = (await revalidateResponse.json()) as {
    ok: boolean;
    snapshot: null | { snapshot_id: string; payload_digest: string };
  };
  expect(revalidation.ok).toBe(true);
  expect(revalidation.snapshot?.snapshot_id).toMatch(/^vsnap_[0-9a-f]{32}$/);
  expect(revalidation.snapshot?.snapshot_id).not.toBe(
    validation.snapshot?.snapshot_id,
  );
  await expect(page.getByText(/This exact draft can create one run/i)).toBeVisible();

  const createRequestPromise = page.waitForRequest(
    (request) =>
      request.method() === 'POST' &&
      request.url().endsWith(`/api/v1/workflows/${runtime.workflowId}/runs`),
  );
  await page
    .getByRole('button', { name: 'Create run from validated inputs' })
    .click();
  const createRequest = await createRequestPromise;
  await expect(page).toHaveURL(/\/runs\/[^/]+$/);
  expect(createRequest.postDataJSON()).toEqual({
    snapshot_id: revalidation.snapshot?.snapshot_id,
  });
  const runId = page.url().split('/').at(-1);
  expect(runId).toBeTruthy();
  await expect(page.getByTestId('run-status-badge')).toHaveText('planned', {
    timeout: 60_000,
  });
  await expect(page.getByRole('button', { name: 'Start run' })).toBeEnabled();
  const referenceEvidence = page.getByTestId('run-reference-profile');
  await expect(referenceEvidence).toContainText('mm10 browser tiny');
  await expect(referenceEvidence).toContainText('Mus musculus · mm10');
  await expect(referenceEvidence.getByText('1', { exact: true })).toBeVisible();
  await expect(referenceEvidence.getByRole('button', {
    name: /Copy full reference identity digest [0-9a-f]{64}/,
  })).toBeVisible();

  await page.reload();
  await expect(page).toHaveURL(new RegExp(`/runs/${runId}$`));
  await expect(page.getByTestId('run-status-badge')).toHaveText('planned');
  await expect(page.getByRole('button', { name: 'Start run' })).toBeEnabled();
  await expect(page.getByTestId('run-reference-profile')).toContainText(
    'mm10 browser tiny',
  );
});

test('schema workbench sample records and YAML remain operable on mobile @mobile', async ({
  page,
}, testInfo) => {
  const runtime = manifest();
  await page.goto(
    `/workflows/${runtime.workflowId}/new-run?step=samples`,
  );
  await expect(
    page.getByRole('heading', { name: 'Input workbench' }),
  ).toBeVisible();
  await page.getByLabel('Import samples TSV').setInputFiles(runtime.samplesPath);

  const mobileList = page.getByTestId('sample-mobile-list');
  await expect(mobileList).toBeVisible();
  await expect(page.getByTestId('sample-desktop-table')).toBeHidden();
  const sampleInput = mobileList.getByLabel('Sample 1 sample');
  await expect(sampleInput).not.toHaveValue('');
  await sampleInput.fill('x'.repeat(4_097));
  await expect(page.getByTestId('sample-transport-issue')).toContainText(
    'Row 1. Column sample',
  );
  await page.getByRole('tab', { name: 'Review' }).click();
  await expect(page.getByTestId('draft-review-json')).toContainText(
    'preview is unavailable',
  );
  await page.getByRole('tab', { name: 'Samples' }).click();
  await sampleInput.fill('mobile-edited-sample');
  await expect(sampleInput).toHaveValue('mobile-edited-sample');
  await expect(page.getByTestId('sample-transport-issue')).toHaveCount(0);
  await capture(
    page,
    testInfo,
    'input-workbench-samples-mobile-390x844',
    390,
    844,
  );
  await capture(
    page,
    testInfo,
    'input-workbench-samples-mobile-360x800',
    360,
    800,
  );

  await page.getByRole('tab', { name: 'Config' }).click();
  await page.getByRole('button', { name: 'YAML mode' }).click();
  const yamlEditor = page.getByRole('textbox', { name: 'Advanced config YAML' });
  await expect(yamlEditor).toBeVisible();
  await replaceCodeMirror(
    yamlEditor,
    'outdir: results\nthreads: 6\nmobile_field: true\n',
  );
  await expect(yamlEditor).toContainText('mobile_field: true');

  await expect(page.getByRole('tab', { name: 'Review' })).toBeEnabled();
  await page.getByRole('tab', { name: 'Review' }).click();
  await expect(page.getByTestId('draft-review-json')).toContainText(
    'mobile-edited-sample',
  );
  await capture(page, testInfo, 'input-workbench-mobile-390x844', 390, 844);
  await capture(page, testInfo, 'input-workbench-mobile-360x800', 360, 800);
});
