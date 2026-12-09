import { readFileSync, readdirSync } from 'node:fs';
import { fileURLToPath } from 'node:url';
import { join, relative } from 'node:path';

const dist = fileURLToPath(new URL('../dist/', import.meta.url));
const forbidden = /wuepgg(?:3-track)?|epigenome\.wustl\.edu/i;
const files = readdirSync(dist, { recursive: true, withFileTypes: true });
for (const entry of files) {
  if (entry.isDirectory()) continue;
  const path = join(entry.parentPath, entry.name);
  if (!entry.isFile() || forbidden.test(relative(dist, path)) || forbidden.test(readFileSync(path).toString('latin1'))) {
    throw new Error(`Disallowed frontend asset: ${relative(dist, path)}`);
  }
}
console.log(`Checked ${files.filter(entry => entry.isFile()).length} distribution files for excluded viewer references.`);
