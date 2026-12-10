// @vitest-environment node
import { copyFile, mkdir, mkdtemp, rm, writeFile } from 'node:fs/promises';
import { tmpdir } from 'node:os';
import path from 'node:path';
import { build } from 'vite';
import { expect, it } from 'vitest';
import { frontendNotices } from '../../scripts/frontend-notices';

it('checks bundled dev packages and injected Vite helpers when producing notices', async () => {
  const repo = await mkdtemp(path.join(tmpdir(), 'helixweave-notices-'));
  const root = path.join(repo, 'frontend');
  const packages: Record<string, { name: string; version: string; license: string; dev: boolean }> = {};
  async function install(name: string, license: string) {
    const location = 'node_modules/' + name;
    const dir = path.join(root, location);
    const record = { name, license, version: '1.0.0', dev: true };
    packages[location] = record;
    await mkdir(dir, { recursive: true });
    await writeFile(path.join(dir, 'package.json'), JSON.stringify(record));
    await writeFile(path.join(dir, 'LICENSE'), license);
    await writeFile(path.join(dir, 'index.js'), 'export default 42;');
    await writeFile(path.join(root, 'package-lock.json'), JSON.stringify({ packages }));
  }
  const bundle = () => build({
    root, configFile: false, mode: 'update-notices', logLevel: 'silent',
    plugins: [frontendNotices()],
    build: { write: false, lib: { entry: path.join(root, 'entry.js'), formats: ['es'], fileName: 'entry' } },
  });
  try {
    await mkdir(path.join(repo, 'ci'));
    await copyFile(path.resolve('../ci/license-policy.yaml'), path.join(repo, 'ci/license-policy.yaml'));
    await mkdir(path.join(root, 'notices'), { recursive: true });
    await writeFile(path.join(root, 'entry.js'), 'export { default } from "bundled";');
    await install('vite', 'MIT');
    await install('bundled', 'ISC');
    await install('unused-tool', 'MPL-2.0');
    await bundle();
    await install('bundled', 'MPL-2.0');
    await expect(bundle()).rejects.toThrow('Unapproved delivered license for node_modules/bundled: MPL-2.0');
    await install('bundled', 'ISC');
    await install('vite', 'MPL-2.0');
    await expect(bundle()).rejects.toThrow('Unapproved delivered license for node_modules/vite: MPL-2.0');
  } finally {
    await rm(repo, { recursive: true, force: true });
  }
});
