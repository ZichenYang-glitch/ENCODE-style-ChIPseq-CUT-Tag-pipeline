import { defineConfig, devices } from '@playwright/test';

import { AUTH_STORAGE_PATH } from './e2e/auth';

const noProxy = [process.env.NO_PROXY, '127.0.0.1', 'localhost', '::1']
  .filter(Boolean)
  .join(',');
process.env.NO_PROXY = noProxy;
process.env.no_proxy = noProxy;

const protectedBulkProductGate =
  process.env.HELIXWEAVE_REQUIRE_BULK_RNASEQ_PRODUCT_GATE === '1';

if (
  !process.env.ENCODE_PIPELINE_E2E_ROOT ||
  !process.env.ENCODE_PIPELINE_E2E_OWNER
) {
  throw new Error('Run Playwright through `npm run test:e2e`.');
}

export default defineConfig({
  testDir: './e2e',
  testIgnore: [
    '**/*c4-native*',
    ...(process.env.HELIXWEAVE_ENABLE_PERI === 'false' ? [] : ['**/public-workflow.spec.ts']),
  ],
  globalTeardown: './e2e/global-teardown.ts',
  fullyParallel: false,
  workers: 1,
  retries: process.env.CI && !protectedBulkProductGate ? 1 : 0,
  timeout: 90_000,
  expect: { timeout: 20_000 },
  reporter: protectedBulkProductGate
    ? 'github'
    : process.env.CI
      ? [['github'], ['html', { open: 'never' }]]
      : 'list',
  use: {
    baseURL: 'http://127.0.0.1:4173',
    trace: protectedBulkProductGate ? 'off' : 'retain-on-failure',
    screenshot: protectedBulkProductGate ? 'off' : 'only-on-failure',
    video: protectedBulkProductGate ? 'off' : 'retain-on-failure',
  },
  webServer: {
    command: 'exec python3 ../test/browser/platform_runtime.py',
    url: 'http://127.0.0.1:4173',
    timeout: protectedBulkProductGate ? 300_000 : 120_000,
    reuseExistingServer: false,
    stdout: 'pipe',
    stderr: 'pipe',
  },
  projects: [
    {
      name: 'setup',
      testMatch: /auth\.setup\.ts/,
    },
    {
      name: 'desktop-success',
      grep: /@desktop/,
      dependencies: ['setup'],
      use: {
        ...devices['Desktop Chrome'],
        viewport: { width: 1440, height: 900 },
        storageState: AUTH_STORAGE_PATH,
      },
    },
    {
      name: 'mobile-cancel',
      grep: /@mobile/,
      dependencies: ['setup'],
      use: {
        ...devices['Pixel 5'],
        viewport: { width: 390, height: 844 },
        storageState: AUTH_STORAGE_PATH,
      },
    },
  ],
});
