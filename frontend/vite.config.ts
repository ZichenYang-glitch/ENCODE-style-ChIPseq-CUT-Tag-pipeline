/// <reference types="vitest" />
import { defineConfig } from 'vite';
import react from '@vitejs/plugin-react';
import tailwindcss from '@tailwindcss/vite';
import path from 'node:path';
import { frontendNotices } from './scripts/frontend-notices';

export default defineConfig({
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
