// Exercise two independently sealed versions through a UI-enabled wheel.
import assert from 'node:assert/strict';
import { createHash } from 'node:crypto';
import { execFile, spawn } from 'node:child_process';
import { mkdir, mkdtemp, readFile, rename, rm, writeFile } from 'node:fs/promises';
import { tmpdir } from 'node:os';
import { join, resolve } from 'node:path';
import { createInterface } from 'node:readline';
import { fileURLToPath } from 'node:url';
import { promisify } from 'node:util';
import { chromium, expect, request as apiRequest } from '@playwright/test';

const root = fileURLToPath(new URL('../../', import.meta.url));
const python = process.env.HELIXWEAVE_PYTHON ?? 'python3';
const fixturePython = process.env.HELIXWEAVE_FIXTURE_PYTHON ?? python;
for (const key of Object.keys(process.env)) {
  if (/proxy$/i.test(key)) delete process.env[key];
}
const env = Object.fromEntries(
  Object.entries(process.env).filter(([key]) => !/^(ENCODE_PIPELINE_|HELIXWEAVE_)/.test(key)),
);
const testViewer = process.argv.includes('--external-viewer') ? 'https://viewer.example.test/launch' : null;
if (testViewer) env.HELIXWEAVE_VIEWER_URL = testViewer;
const exec = promisify(execFile);
const size = 17_995_618;
const loginPath = '/api/v1/auth/login';

async function catalogManifest(server) {
  const lines = createInterface({ input: server.stdout, signal: AbortSignal.timeout(120_000) });
  for await (const line of lines) {
    if (line.startsWith('CATALOG_PAGE_READY ')) {
      return JSON.parse(line.slice('CATALOG_PAGE_READY '.length));
    }
  }
  throw new Error('The packaged archive fixture did not become ready. Check the API and CLI output.');
}

async function revokeMemberSessions(manifest, userId) {
  const admin = await apiRequest.newContext({ baseURL: manifest.api_base });
  try {
    const login = await admin.post(loginPath, {
      data: { username: manifest.admin_username, password: manifest.admin_password },
    });
    assert.equal(login.status(), 200);
    const { cookies } = await admin.storageState();
    const csrf = cookies.find((cookie) => cookie.name === 'helixweave_csrf');
    assert(csrf, 'the administrator login did not issue a CSRF cookie');
    const revoked = await admin.post(`/api/v1/auth/accounts/${userId}/sessions/revoke`, {
      headers: { 'X-CSRF-Token': csrf.value },
    });
    assert.equal(revoked.status(), 200);
    const { revoked_count: count } = await revoked.json();
    assert(count > 0, 'no member session was revoked');
    return count;
  } finally {
    await admin.dispose();
  }
}

async function openVersion(browser, manifest, fixture, work) {
  const context = await browser.newContext({ baseURL: manifest.api_base, locale: 'zh-CN' });
  const page = await context.newPage();
  const external = [];
  const errors = [];
  const launches = [];
  page.on('pageerror', error => errors.push(error.message));
  await context.route('**/*', async route => {
    const request = route.request();
    if (new URL(request.url()).origin === manifest.api_base) return route.continue();
    if (testViewer && request.url() === testViewer && request.isNavigationRequest()) {
      launches.push({
        url: request.url(),
        hasCookie: (await request.headerValue('cookie')) !== null,
        hasReferrer: (await request.headerValue('referer')) !== null,
      });
      return route.fulfill({ contentType: 'text/html', body: '<link rel="icon" href="data:,"><title>Viewer fixture</title>' });
    }
    external.push(request.url());
    return route.abort();
  });
  try {
    await page.goto('/');
    await page.locator('#login-username').fill(manifest.member_username);
    await page.locator('#login-password').fill(manifest.member_password);
    const login = page.waitForResponse(response => new URL(response.url()).pathname === loginPath);
    await page.getByRole('button', { name: 'Sign in', exact: true }).click();
    const { principal } = await (await login).json();
    assert.equal(principal.role, 'member');
    await page.getByRole('navigation', { name: 'Primary' }).getByRole('link', { name: 'Catalog' }).click();
    const form = page.getByRole('form', { name: 'Find experiments' });
    await form.getByLabel('Project').selectOption(manifest.project_id);
    await form.getByRole('button', { name: 'Find experiments' }).click();
    await page.getByRole('list', { name: 'Experiments' }).getByRole('button', { name: manifest.current_name }).click();
    const row = page.getByTestId('archived-track-version').and(page.locator(`[data-archive-version-id="${fixture.archive_version_id}"]`));
    const path = `/api/v1/catalog/projects/${fixture.project_id}/experiments/${fixture.experiment_id}/archived-tracks/${fixture.archive_version_id}/content`;
    const firstByte = page.waitForResponse(response => new URL(response.url()).pathname === path);
    await row.getByRole('link', { name: `View version ${fixture.version_number} · signal.bw` }).click();
    const details = page.getByTestId('archived-track-viewer');
    await expect(details).toHaveAttribute('data-archive-version-id', fixture.archive_version_id);
    await expect(details.getByTestId('archived-track-source')).toContainText(fixture.source.result_revision_id);
    const link = details.getByRole('link', { name: 'Download data' });
    await expect(link).toHaveAttribute('href', manifest.api_base + path);
    const probe = await firstByte;
    assert.equal(probe.status(), 206);
    assert.equal(probe.headers()['content-range'], `bytes 0-0/${fixture.size_bytes}`);
    assert.equal(probe.request().headers().range, 'bytes=0-0');
    assert.equal(probe.headers()['content-length'], '1');
    await probe.finished();
    const probeBytes = (await probe.request().sizes()).responseBodySize;
    assert.equal(probeBytes, 1);
    const downloading = page.waitForEvent('download');
    await link.click();
    const file = await downloading;
    const bytes = await readFile(await file.path());
    const sha256 = createHash('sha256').update(bytes).digest('hex');
    assert.equal(bytes.length, fixture.size_bytes);
    assert.equal(sha256, fixture.content_sha256);
    const viewerLink = page.getByRole('link', { name: 'Open in external viewer' });
    assert.deepEqual(launches, []);
    if (testViewer) {
      const fragment = new URLSearchParams({
        project: fixture.project_id, experiment: fixture.experiment_id, archive: fixture.archive_version_id,
      });
      const href = `${testViewer}#${fragment}`;
      await expect(viewerLink).toHaveAttribute('href', href);
      const opening = page.waitForEvent('popup');
      await viewerLink.click();
      const popup = await opening;
      await expect(popup).toHaveURL(href);
      assert.equal(await popup.evaluate(() => window.opener === null), true);
      assert.deepEqual(launches, [{ url: testViewer, hasCookie: false, hasReferrer: false }]);
      await popup.close();
    } else {
      await expect(viewerLink).toHaveCount(0);
    }
    if (fixture.version_number === 1) {
      const archive = join(work, 'archive');
      const offline = join(work, 'offline-archive');
      await rename(archive, offline);
      try {
        await page.reload();
        await expect(page.getByRole('alert')).toContainText('The archived copy is offline.');
        await expect(link).toHaveCount(0);
      } finally {
        await rename(offline, archive);
      }
      await revokeMemberSessions(manifest, principal.user_id);
      await page.reload();
      await expect(page.getByRole('alert')).toContainText('You do not have access');
      await expect(link).toHaveCount(0);
    }
    assert.deepEqual(external, []);
    assert.deepEqual(errors, []);
    return {
      version: fixture.version_number,
      sha256,
      bytes: bytes.length,
      probe_bytes: probeBytes,
      external_requests: external.length + launches.length,
      viewer_requests: launches,
    };
  } finally {
    await context.close();
  }
}

const outputParent = resolve(process.env.HELIXWEAVE_ARCHIVE_TEST_DIR ?? tmpdir());
await mkdir(outputParent, { recursive: true });
const out = await mkdtemp(join(outputParent, 'track-archive-'));
const work = await mkdtemp(join(tmpdir(), 'helixweave-archive-fixture-'));
let server;
let serverClosed;
let browser;
try {
  await exec(python, [
    '-I', '-S', join(root, 'scripts/checkout_bootstrap.py'),
    '--repository-root', root, 'installed-artifact',
  ], { cwd: work, env, timeout: 20_000 });
  await exec(fixturePython, [
    '-I', join(root, 'test/browser/archive_track_fixtures.py'), '--dest', join(work, 'pool'),
  ], { env, timeout: 45_000 });
  server = spawn(python, [
    '-I', join(root, 'test/browser/catalog_page_server.py'), '--archive-work', work,
  ], { cwd: work, env, stdio: ['ignore', 'pipe', 'inherit'] });
  server.on('error', (error) => process.stderr.write(`${error.message}\n`));
  serverClosed = new Promise((done) => server.once('close', done));
  const manifest = await catalogManifest(server);
  const fixtures = manifest.archive_versions;
  assert.deepEqual(fixtures.map((fixture) => fixture.version_number), [1, 2]);
  assert(fixtures.every((fixture) => fixture.size_bytes === size));
  assert(fixtures.every((fixture) => fixture.restored_version_id === fixture.archive_version_id));
  assert.notEqual(fixtures[0].content_sha256, fixtures[1].content_sha256);
  assert.notEqual(fixtures[0].archive_version_id, fixtures[1].archive_version_id);
  browser = await chromium.launch({ args: ['--no-proxy-server'] });
  const evidence = [];
  for (const fixture of fixtures.toReversed()) {
    evidence.push(await openVersion(browser, manifest, fixture, work));
  }
  const receipt = {
    chromium: browser.version(),
    frontend_identity: manifest.frontend_identity,
    account_role: 'member',
    retired_sources: true,
    evidence,
  };
  await writeFile(join(out, 'receipt.json'), JSON.stringify(receipt, null, 2) + '\n');
  console.log(JSON.stringify({ receipt: join(out, 'receipt.json'), evidence }, null, 2));
} finally {
  try {
    await browser?.close();
  } finally {
    if (server && server.exitCode === null && server.signalCode === null) server.kill('SIGTERM');
    await serverClosed;
    await rm(work, { recursive: true, force: true });
  }
}
