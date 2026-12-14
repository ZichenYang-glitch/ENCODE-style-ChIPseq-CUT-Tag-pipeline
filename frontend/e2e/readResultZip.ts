import type { Download } from '@playwright/test';
import { Uint8ArrayReader, Uint8ArrayWriter, ZipReader } from '@zip.js/zip.js/index-native.js';
import { readFile } from 'node:fs/promises';

export async function readResultZip(download: Download) {
  const input = new Uint8ArrayReader(await readFile((await download.path())!));
  const zip = new ZipReader(input, { useWebWorkers: false });
  const files = new Map<string, Buffer>();
  try {
    for (const entry of await zip.getEntries()) {
      if (entry.directory || files.has(entry.filename)) throw new Error('Unexpected or duplicate ZIP entry');
      const data = await entry.getData(new Uint8ArrayWriter(), { checkSignature: true });
      files.set(entry.filename, Buffer.from(data));
    }
  } finally {
    await zip.close();
  }
  const manifest = JSON.parse(files.get('download-manifest.json')!.toString());
  files.delete('download-manifest.json');
  return { manifest, files };
}
