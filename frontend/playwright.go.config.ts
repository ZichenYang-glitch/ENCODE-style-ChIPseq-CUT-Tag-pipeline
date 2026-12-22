import { defineConfig, devices } from '@playwright/test';

export default defineConfig({
  testDir: './e2e-go',
  testIgnore: process.env.HELIXFOLIO_BINARY ? [] : ['**/helixfolio.spec.ts'],
  workers: 1,
  retries: 0,
  use: { actionTimeout: 15_000 },
  timeout: 90_000,
  expect: { timeout: 15_000 },
  projects: [{ name: 'chromium', use: { ...devices['Desktop Chrome'] } }],
});
