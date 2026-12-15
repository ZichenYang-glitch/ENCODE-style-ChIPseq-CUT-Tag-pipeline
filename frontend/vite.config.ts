/// <reference types="vitest" />
import { defineConfig } from 'vite';
import react from '@vitejs/plugin-react';
import tailwindcss from '@tailwindcss/vite';
import { createHash } from 'node:crypto';
import { existsSync, readdirSync, readFileSync } from 'node:fs';
import path from 'node:path';
import { frontendNotices } from './scripts/frontend-notices';

// Only ship the public table metadata requested by a Pack view. A view can
// accompany the Pack or ship separately for an existing read-only Pack.
function qualityReports() {
  const packs = path.resolve(__dirname, '../packs');
  if (!existsSync(packs)) return [];
  return readdirSync(packs).flatMap(name => {
    const dir = path.join(packs, name);
    const local = path.join(dir, 'workbench.qc.json');
    const view = existsSync(local) ? local : path.join(__dirname, 'pack-views', name + '.json');
    if (!existsSync(view)) return [];
    const { source_role, format_profile, summary, groups } = JSON.parse(readFileSync(view, 'utf8'));
    const lock = JSON.parse(readFileSync(path.join(dir, 'pack.lock.json'), 'utf8'));
    const raw = readFileSync(path.join(dir, 'dictionary.json'));
    if (createHash('sha256').update(raw).digest('hex') !== lock.files['dictionary.json']) {
      throw new Error(`Stale QC dictionary for ${name}`);
    }
    const { formats, metrics } = JSON.parse(raw.toString('utf8'));
    const format = formats[format_profile];
    if (format?.visibility !== 'public' || format.reader !== 'tsv' || format.encoding !== 'identity' || !format.blank_sample_index) {
      throw new Error(`Expected a public indexed TSV for ${name}`);
    }
    const sources = Object.entries<{ source_role: string; value_column: string; record_count_role?: string }>(metrics)
      .filter(([, m]) => m.source_role === source_role && m.record_count_role);
    const columns = format.columns.slice(1).map(({ name, unit, header_integer }: {
      name: string; unit: string; header_integer?: object;
    }) => {
      const count = sources.find(([, m]) => m.value_column === name);
      return { name, unit, header_integer, metric: count?.[0], ownerRole: count?.[1].record_count_role };
    });
    return [{ source_role, format_profile, summary, groups, contract: lock.result_contract_sha256, columns }];
  });
}

export default defineConfig({
  define: { __QC_REPORTS__: JSON.stringify(qualityReports()) },
  plugins: [react(), tailwindcss(), frontendNotices()],
  build: {
    commonjsOptions: { strictRequires: true },
    rollupOptions: {
      input: {
        main: path.resolve(__dirname, 'index.html'),
        tracks: path.resolve(__dirname, 'viewer.html'),
      },
    },
  },
  server: {
    proxy: { '/api': process.env.VITE_API_PROXY_TARGET ?? 'http://127.0.0.1:8000' },
  },
  resolve: { alias: { '@': path.resolve(__dirname, './src') } },
  test: {
    globals: true,
    environment: './src/test/jsdom-environment.ts',
    setupFiles: ['./src/test/setup.ts'],
    exclude: ['e2e/**', 'e2e-go/**', 'node_modules/**', 'dist/**'],
  },
});
