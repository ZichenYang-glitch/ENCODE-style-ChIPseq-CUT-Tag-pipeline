import { execFileSync } from 'node:child_process';
import { readFile, rename, writeFile } from 'node:fs/promises';
import { dirname, join } from 'node:path';
import { expect } from '@playwright/test';
import { test } from './site';

// The optional archive is distributed separately. Test its public CLI on demand.
test('publish labelled samples and recover a complete filtered export', { tag: '@folio' }, async ({ page, site }, info) => {
  const plugin = process.env.HELIXFOLIO_BINARY!;
  const button = (name: string) => page.getByRole('button', { name, exact: true });
  const dialog = page.getByRole('dialog');
  const saved = () => page.waitForResponse(r => r.url().endsWith('/intake-draft') && r.request().method() === 'PUT');
  await page.setViewportSize({ width: 1440, height: 900 });
  await page.goto(site.origin + '/workflows/' + site.workflow + '/new-run');
  await button('Import TSV').click();
  await dialog.getByLabel('Table with header').fill('sample\tfragments\nCedar\t8\nWillow\t9');
  const imported = saved();
  await button('Append records').click();
  expect((await imported).status()).toBe(200);
  await button('Sample details').click();
  await button('Paste TSV').click();
  await dialog.getByLabel('Sample details TSV').fill([
    'sample_id\tdisplay_name\tsource_id\tbatch_id\tcell_type\texperiment_type\tcondition',
    'Willow\tControl\t0002\tB01\tNPC\tDemo\tDay 2',
    'Cedar\tControl\t0001\tB01\tiPSC\tDemo\tDay 1',
  ].join('\n'));
  await expect(button('Apply details')).toBeEnabled();
  await button('Edit cells').click();
  await expect(dialog.getByLabel('Record 1 Source ID')).toHaveValue('0001');
  await page.screenshot({ path: info.outputPath('sample-details.png') });
  const updated = saved();
  await button('Apply details').click();
  expect((await updated).status()).toBe(200);
  await page.reload();
  await expect(page.getByText('Control', { exact: true })).toHaveCount(2);
  await button('Review').click();
  await button('Prepare run').click();
  await page.waitForURL('**/runs/*?view=evidence');
  const run = new URL(page.url()).pathname.split('/').pop()!;
  await button('Start run').click();
  await expect(page.getByRole('region', { name: 'Run status' }).getByText('Results published', { exact: true })).toBeVisible({ timeout: 30_000 });
  const state = await (await page.request.get(site.origin + '/api/v1/runs/' + run)).json();
  const generation = state.run.current_generation_id;
  const source = join(site.bundleRoot, 'runs', run, 'generations', generation);
  const handoff = info.outputPath('handoff.json');
  await writeFile(handoff, execFileSync(site.binary,
    ['bundle', 'handoff', run, '--generation', generation, '--with-sample-annotations', '--json'],
    { env: { HELIXWEAVE_URL: site.origin, HELIXWEAVE_TOKEN: site.token } }), { mode: 0o600 });
  const root = info.outputPath('archive');
  const target = info.outputPath('export');
  const folio = (dir: string, ...args: string[]) => JSON.parse(execFileSync(plugin, ['--root', dir, ...args, '--json'],
    { encoding: 'utf8', env: { PATH: dirname(site.binary) + ':' + process.env.PATH } }));
  const archive = () => folio(root, 'archive', source, '--handoff', handoff);
  expect(archive().status).toBe('archived');
  expect(archive().status).toBe('unchanged');
  const filters = ['--cell-type', 'iPSC', '--experiment-type', 'Demo'];
  const found = folio(root, 'search', ...filters);
  expect(found.matches).toEqual([expect.objectContaining({ sample_id: 'Cedar', source_id: '0001', display_name: 'Control' })]);
  expect(folio(root, 'export', target, ...filters)).toMatchObject({ generations: 1, matched_rows: 1, samples_in_generations: 2 });
  expect(await readFile(join(target, 'runs', run, generation, 'manifest.json'))).toEqual(await readFile(join(source, 'manifest.json')));
  await rename(join(target, 'catalog.sqlite'), info.outputPath('old-index.sqlite'));
  expect(folio(target, 'reindex').generations).toBe(1);
  expect(folio(target, 'search', ...filters)).toEqual(found);
  expect(folio(target, 'search', '--source-id', '0002').matches[0].sample_id).toBe('Willow');
});
