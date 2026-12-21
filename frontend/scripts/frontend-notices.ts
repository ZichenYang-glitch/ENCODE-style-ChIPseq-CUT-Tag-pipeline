import { createHash } from 'node:crypto';
import { readFileSync, readdirSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';
import { parse } from 'yaml';
import type { OutputBundle } from 'rollup';
import type { Plugin, ResolvedConfig } from 'vite';

interface LockedPackage {
  name?: string;
  version: string;
  license: string;
  dev?: boolean;
}

// These npm tarballs omit their monorepo's license file.
const upstream = new Map([
  ['@rjsf/core@6.6.2', 'rjsf-6.6.2.txt'],
  ['@rjsf/utils@6.6.2', 'rjsf-6.6.2.txt'],
  ['@rjsf/validator-ajv8@6.6.2', 'rjsf-6.6.2.txt'],
  // https://github.com/cfworker/cfworker/blob/b9555653457eb36d68d417a78cacff6ff140eb17/LICENSE.md
  ['@cfworker/json-schema@4.1.9', 'cfworker-4.1.9.txt'],
  ['@radix-ui/react-compose-refs@1.1.2', 'radix-ui-mit.txt'],
  ['react-resizable-panels@2.1.7', 'react-resizable-panels-mit.txt'],
  ['@uiw/react-codemirror@4.25.11', 'uiw-4.25.11.txt'],
  ['@uiw/codemirror-extensions-basic-setup@4.25.11', 'uiw-4.25.11.txt'],
]);
const filename = 'THIRD_PARTY_NOTICES.txt';

function packageNotice(root: string, location: string, record: LockedPackage): [string, string] {
  const directory = join(root, location);
  const name = record.name ?? location.split('node_modules/').pop();
  const coordinate = name + '@' + record.version;
  const installed = JSON.parse(readFileSync(join(directory, 'package.json'), 'utf8'));
  if (installed.name !== name || installed.version !== record.version ||
      !record.license || installed.license !== record.license) {
    throw new Error('Installed package differs from npm lock: ' + location);
  }
  const texts: string[] = [];
  const entries = readdirSync(directory, { withFileTypes: true })
    .filter(entry => entry.isFile()).map(entry => entry.name).sort();
  const licenses = entries.filter(file => /^(?:licen[cs]e|copying)(?:$|[._ -])/i.test(file));
  const fallback = upstream.get(coordinate);
  if (licenses.length) {
    for (const file of licenses) {
      texts.push(readFileSync(join(directory, file), 'utf8'));
    }
  } else if (fallback) {
    texts.push(readFileSync(join(root, 'notices', fallback), 'utf8'));
  } else {
    throw new Error('Missing upstream license text for ' + coordinate);
  }
  for (const file of entries.filter(file => /^(?:notices?|copyright)(?:$|[._ -])/i.test(file))) {
    texts.push(readFileSync(join(directory, file), 'utf8'));
  }
  if (texts.some(text => !text.trim())) throw new Error('Empty notice for ' + coordinate);
  const text = texts.join('\n').replace(/\r\n/g, '\n').replace(/[\t ]+$/gm, '').trimEnd();
  return [coordinate + ' (' + record.license + ')', text];
}

function renderNotices(root: string, bundle: OutputBundle): string {
  const lockBytes = readFileSync(join(root, 'package-lock.json'));
  const packages: Record<string, LockedPackage> = JSON.parse(lockBytes.toString('utf8')).packages;
  const locations = new Set(Object.keys(packages).filter(path => path && !packages[path].dev));
  // Vite injects preload and CommonJS helpers. Its license file includes their notices.
  locations.add('node_modules/vite');
  const prefix = root.replace(/\\/g, '/') + '/';
  for (const chunk of Object.values(bundle)) {
    if (chunk.type !== 'chunk') continue;
    for (const id of Object.keys(chunk.modules)) {
      const path = id.replace(/\\/g, '/').replace(/^\0/, '');
      if (!path.startsWith(prefix + 'node_modules/')) continue;
      const location = path.slice(prefix.length)
        .match(/^(node_modules\/(?:.*\/node_modules\/)?(?:@[^/]+\/)?[^/?]+)/)?.[1];
      if (!location || !packages[location]) throw new Error('Unresolved bundled npm module: ' + id);
      locations.add(location);
    }
  }
  const policy = parse(readFileSync(join(root, '..', 'ci', 'license-policy.yaml'), 'utf8'));
  const allowed = new Set<string>(policy.allowed);
  const groups = new Map<string, Set<string>>();
  for (const location of [...locations].sort()) {
    if (!allowed.has(packages[location].license)) {
      throw new Error(`Unapproved delivered license for ${location}: ${packages[location].license}`);
    }
    const [label, text] = packageNotice(root, location, packages[location]);
    const labels = groups.get(text) ?? new Set<string>();
    labels.add(label);
    groups.set(text, labels);
  }
  const digest = createHash('sha256').update(lockBytes).digest('hex');
  const sections = ['HelixWeave frontend third-party notices\nnpm package-lock.json SHA-256 ' + digest];
  for (const [text, labels] of groups) {
    sections.push([...labels].sort().join('\n') + '\n\n' + text);
  }
  return sections.join('\n\n' + '='.repeat(72) + '\n\n') + '\n';
}

export function frontendNotices(): Plugin {
  let config: ResolvedConfig;
  return {
    name: 'helixweave-frontend-notices',
    apply: 'build',
    configResolved(resolved) {
      config = resolved;
    },
    generateBundle(_options, bundle) {
      const source = renderNotices(config.root, bundle);
      const reviewed = join(config.root, 'notices', filename);
      if (config.mode === 'update-notices') {
        writeFileSync(reviewed, source);
      } else if (readFileSync(reviewed, 'utf8') !== source) {
        throw new Error('Frontend notices changed. Run npm run notices:update and review the license texts.');
      }
      this.emitFile({ type: 'asset', fileName: filename, source });
    },
  };
}
