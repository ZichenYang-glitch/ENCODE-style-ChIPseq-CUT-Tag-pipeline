import { execFileSync } from 'node:child_process';
import { readFile } from 'node:fs/promises';
import { join } from 'node:path';
import { expect, type Page } from '@playwright/test';
import { test, sha } from './site';

for (const mode of ['native', 'reverse'] as const) {
  test.describe(mode, () => {
    test.use({ packSet: mode, tokenScopes: 'read,draft,execute' });

    test('sample QC follows sealed owners and downloads the selected report', { tag: '@handoff' }, async ({ page, site }, info) => {
      const api = site.origin + '/api/v1/';
      const workflow = api + 'workflows/' + site.workflow + '/';
      const headers = {
        Origin: site.origin,
        'X-CSRF-Token': (await page.context().cookies()).find(c => c.name === 'helixweave_csrf')!.value,
      };
      const draft = await (await page.request.get(workflow + 'intake-draft')).json();
      const base = { draft_id: draft.draft_id, base_revision: draft.revision, contract_sha256: draft.contract_sha256 };
      const scan = await page.request.post(api + 'intake-scans', { headers, data: { ...base, root_id: 'intake' } });
      await expect(scan).toBeOK();
      const { proposal_id, proposal_digest } = (await scan.json()).pairing_proposal;
      const [fixture] = JSON.parse(await readFile('../packs/hitrac-preprocess/fixtures/conformance.json', 'utf8'));
      const input = { config: fixture.inputs.config, options: {} };
      const save = await page.request.put(workflow + 'intake-draft', { headers, data: {
        ...base, ...input, sample_rows: draft.sample_rows, commands: [{ type: 'apply_pairing', pairing_proposal_id: proposal_id, proposal_digest }],
      } });
      await expect(save).toBeOK();
      const { revision, sample_rows } = await save.json();
      const issue = await page.request.post(workflow + 'validate', { headers, data: {
        ...base, ...input, mode: 'issue_snapshot', base_revision: revision, samples: sample_rows.map((r: { cells: object }) => r.cells),
      } });
      await expect(issue).toBeOK();
      const snapshot = await issue.json();
      expect(snapshot.valid).toBe(true);
      const { run } = JSON.parse(execFileSync(site.binary, [
        'run', 'submit', site.workflow, '--operation-key', mode, '--snapshot-id', snapshot.snapshot_id,
        '--confirm-snapshot', snapshot.snapshot_sha256, '--wait', '--json',
      ], { encoding: 'utf8', env: { ...process.env, HELIXWEAVE_URL: site.origin, HELIXWEAVE_TOKEN: site.token } }));
      expect(run.state).toBe('succeeded');
      const generation = run.current_generation_id;
      const sealed = join(site.bundleRoot, 'runs', run.run_id, 'generations', generation);
      const bytes = await readFile(join(sealed, 'results/tracPre_summary.txt'));
      const { owners } = JSON.parse(await readFile(join(sealed, 'samples.json'), 'utf8'));
      const [headings, ...rows] = bytes.toString().trimEnd().split('\n').map(line => line.split('\t'));
      expect(rows[0][0]).toBe(mode === 'native' ? 's000002' : 's000001');
      const downloads: string[] = [];
      page.on('request', req => {
        if (new URL(req.url()).pathname.endsWith('/download')) downloads.push(req.url());
      });
      await page.setViewportSize({ width: 1440, height: 1024 });
      await page.goto(site.origin + '/runs/' + run.run_id);
      await page.getByRole('link', { name: 'Results', exact: true }).click();
      const report = page.getByRole('region', { name: 'Workflow report' });
      const table = report.getByRole('table', { name: 'Sample summary' });
      await expect(table).toBeVisible();
      await expect(table.locator('tbody button')).toHaveCount(2);
      await expect(page.getByText('Current handoff · Blocked')).toBeVisible();
      await expect(page.getByRole('table', { name: 'QC measurements' }).locator('tbody tr')).toHaveCount(4);
      const capture = async (name: string) => {
        await expect.poll(() => page.evaluate(() => document.documentElement.scrollWidth - window.innerWidth)).toBeLessThanOrEqual(0);
        await page.screenshot({ path: info.outputPath(name + '.png'), animations: 'disabled' });
      };
      const status = page.getByRole('region', { name: 'Result status' });
      const reason = status.getByText(/MISSING_ROLE\./);
      await expect(reason).toBeHidden();
      await capture('summary');
      for (const width of [1280, 390]) {
        await page.setViewportSize({ width, height: 844 });
        await expect(status.getByText('Downstream handoff blocked')).toBeInViewport();
        await expect(status.getByText('Required outputs are missing.')).toBeInViewport();
        await expect(report.getByRole('button', { name: /Download original/ })).toBeInViewport();
        await capture('blocked-' + width);
        const details = status.getByText('Handoff details');
        await details.press('Enter');
        await expect(reason).toBeVisible();
        await details.press('Space');
        await expect(reason).toBeHidden();
      }
      await page.setViewportSize({ width: 1440, height: 1024 });
      for (const { execution_token, sample_id } of owners) {
        const row = rows.find(r => r[0] === execution_token)!;
        const button = table.getByRole('button', { name: JSON.stringify(sample_id), exact: true });
        const summary = button.locator('xpath=ancestor::tr').locator('td .metric');
        await expect(summary).toHaveText([row[1], row[3], row[4], row[10], row[11]]);
        await button.click();
        await expect(report.locator('dt')).toHaveText(headings.slice(1));
        await expect(report.locator('dd .metric')).toHaveText(row.slice(1));
        await expect(report.locator('h4')).toHaveText(['Input and alignment', 'All PETs', 'No-background PETs']);
        if (mode === 'native' && execution_token === 's000001') {
          const identity = table.locator('tr[id] p');
          await expect(identity).toBeHidden();
          await report.evaluate(el => el.scrollIntoView({ block: 'start' }));
          await capture('expanded');
          await page.getByRole('button', { name: 'Switch to Dark Room' }).click();
          await page.setViewportSize({ width: 390, height: 844 });
          await report.evaluate(el => el.scrollIntoView({ block: 'start' }));
          await capture('narrow-dark');
          await button.press('PageDown');
          await expect(report.locator('dd').last()).toBeInViewport({ ratio: 1 });
          await expect(identity).toBeInViewport({ ratio: 1 });
          await expect(identity.locator('span')).toHaveText([`Sample ${JSON.stringify(sample_id)}`, `Execution ID ${execution_token}`]);
          await expect(button).toBeFocused();
          expect(await table.locator('..').evaluate(el => el.scrollWidth - el.clientWidth)).toBe(0);
        }
        await button.click();
      }
      const download = page.waitForEvent('download');
      await report.getByRole('button', { name: /Download original/ }).click();
      const file = await download;
      expect(file.suggestedFilename()).toBe('tracPre_summary.txt');
      expect(await readFile(await file.path())).toEqual(bytes);
      const url = api + 'runs/' + run.run_id + '/artifacts/hitrac_summary/download?generation_id=' + generation;
      expect(downloads).toEqual([url, url]);
      await page.getByRole('button', { name: 'Review quality checks' }).click();
      await expect(page.locator('[data-membership="unknown"]').first()).toBeInViewport();
      await expect(page.getByText('Current handoff · Blocked')).toBeAttached();
      console.log(mode, generation, '30 cells matched, download SHA-256', sha(bytes));
      if (mode === 'reverse') {
        await switchGeneration(page, api, run.run_id, generation, url);
      } else {
        // Simulate conflicting owner evidence in the browser only. The
        // authorized download remains available even when the join fails.
        await page.route(api + 'runs/' + run.run_id + '/artifacts?generation_id=' + generation, async route => {
          const result = await (await route.fetch()).json();
          result.artifacts.find((file: { scope: { kind: string } }) => file.scope.kind === 'sample').scope.id = 'conflict';
          await route.fulfill({ json: result });
        });
        await page.reload();
        await expect(report.getByRole('alert')).toContainText('could not be matched');
        await expect(table).toHaveCount(0);
        await expect(page.getByRole('table', { name: 'QC measurements' }).locator('tbody tr')).toHaveCount(4);
        expect(downloads).toEqual([url, url]);
        const original = page.waitForEvent('download');
        await report.getByRole('button', { name: /Download original/ }).click();
        expect(await readFile(await (await original).path())).toEqual(bytes);
        console.log('Simulated owner conflict: preview withheld, QC intact, original bytes matched');
      }
    });
  });
}

// The synthetic emitter publishes once. Add a historical, undeclared
// generation in the browser only. Keep the selected report on the real API.
async function switchGeneration(page: Page, api: string, run_id: string, current: string, downloadUrl: string) {
  const base = api + 'runs/' + run_id + '/';
  const previous = { run_id, generation_id: 'previous', attempt_id: 'earlier', manifest_sha256: 'e'.repeat(64) };
  await page.route(base + 'generations', async route => {
    const inventory = await (await route.fetch()).json();
    inventory.generations.push({ ...previous, current: false, state: 'retained', retention_policy: 'standard' });
    await route.fulfill({ json: inventory });
  });
  const history = {
    'generations/previous/handoff': { bundle_json: '{}', bundle_json_sha256: sha('{}'), consumers: [], issues: [] },
    'browser-session?generation_id=previous': { tracks: [] },
    'artifacts?generation_id=previous': { artifacts: [], next_cursor: null },
    'qc-metrics?generation_id=previous': {
      matrix_columns: [], metrics: [{ metric: 'Historical count', membership: 'unknown', sample_id: '', value: '93' }],
    },
  };
  for (const [url, payload] of Object.entries(history)) {
    await page.route(base + url, route => route.fulfill({ json: { ...previous, ...payload } }));
  }
  await page.reload();
  const picker = page.getByLabel('Result version');
  const report = page.getByRole('region', { name: 'Workflow report' });
  const toggle = report.locator('tbody button').first();
  await toggle.click();
  await expect(report.locator('dt')).toHaveCount(15);
  const historical = page.getByText('Historical count', { exact: true });
  const files: string[] = [];
  page.on('download', file => files.push(file.suggestedFilename()));
  for (const operation of ['download', 'preview']) {
    const held = Promise.withResolvers<void>();
    const release = Promise.withResolvers<void>();
    const finished = Promise.withResolvers<void>();
    await page.route(downloadUrl, async route => {
      const response = await route.fetch();
      held.resolve();
      await release.promise;
      try { await route.fulfill({ response }); } finally { finished.resolve(); }
    }, { times: 1 });
    try {
      if (operation === 'download') await report.getByRole('button', { name: /Download original/ }).click();
      else await picker.selectOption(current);
      await held.promise;
      await picker.selectOption('previous');
      await expect(historical).toBeVisible();
      await expect(report).toHaveCount(0);
    } finally { release.resolve(); }
    await finished.promise;
    await expect(report).toHaveCount(0);
  }
  await picker.selectOption(current);
  await expect(toggle).toHaveAttribute('aria-expanded', 'false');
  await expect(historical).toHaveCount(0);
  expect(files).toEqual([]);
  console.log('Simulated history: four switches, delayed preview and download discarded');
}
