import { fetchApiResponse } from '../../api/fetcher';
import type { RunArtifact } from '../../api/generated/models';
import { getDownloadRunArtifactUrl } from '../../api/generated/runs/runs';
import { saveArtifactBlob } from './artifactDownload';

interface ResultZipOptions {
  runId: string;
  generationId: string;
  files: readonly { artifact: RunArtifact; path: string }[];
  filename: string;
  manifest: string;
  signal: AbortSignal;
  onProgress: (progress: { filesDone: number; bytesDone: number }) => void;
}

export class ResultZipError extends Error {
  constructor(message: string, readonly unavailableId?: string) {
    super(message);
    this.name = 'ResultZipError';
  }
}

export const downloadManifestName = 'download-manifest.json';
const blobLimit = 128 * 1024 * 1024;
const tooLarge = 'This browser can download ZIPs up to 128 MiB. Select fewer files or use a browser that supports saving directly to disk.';
const wrongSize = 'File size differs from the inventory. ZIP download stopped.';

function pickDestination({ files, filename, generationId }: ResultZipOptions, manifest: Blob) {
  // Reserve room for the two copies of each UTF-8 path, headers and directory.
  const encoder = new TextEncoder();
  let estimate = manifest.size + 512;
  for (const { artifact, path } of files) {
    if (artifact.generation_id !== generationId || !Number.isSafeInteger(artifact.size_bytes) || artifact.size_bytes < 0) {
      throw new ResultZipError('Invalid file inventory. Refresh the results and try again.');
    }
    estimate += artifact.size_bytes + 256 + 2 * encoder.encode(path).length;
  }
  if (estimate <= blobLimit) return null;

  // The picker requires user activation, so call it before loading the ZIP code.
  const browser = globalThis as typeof globalThis & {
    showSaveFilePicker?: (options: { suggestedName: string }) => Promise<FileSystemFileHandle>;
  };
  if (!browser.showSaveFilePicker) throw new ResultZipError(tooLarge);
  return browser.showSaveFilePicker({ suggestedName: filename });
}

async function writeArchive(output: WritableStream<Uint8Array>, manifest: Blob, options: ResultZipOptions) {
  const { runId, generationId, files, signal, onProgress } = options;
  const { ZipWriter } = await import('@zip.js/zip.js/lib/zip-core-writer.js');
  signal.throwIfAborted();
  // Write sequentially to keep backpressure and let zip.js select ZIP64 as needed.
  const zip = new ZipWriter(output, { level: 0, useWebWorkers: false, preventClose: true, signal });
  let filesDone = 0;
  let bytesDone = 0;
  let lastReport = -Infinity;
  for (const { artifact, path } of files) {
    signal.throwIfAborted();
    const { artifact_id: id, size_bytes: size } = artifact;
    const url = getDownloadRunArtifactUrl(runId, id, { generation_id: generationId });
    const response = await fetchApiResponse(url, { method: 'GET', redirect: 'error', signal });
    if (response.status !== 200 || !response.body) {
      await response.body?.cancel().catch(() => undefined);
      if ([401, 403, 404, 410].includes(response.status)) {
        throw new ResultZipError('A selected file is unavailable. Review your selection and try again.', id);
      }
      throw new ResultZipError('Could not read a complete file. Try downloading the ZIP again.');
    }

    let received = 0;
    const stream = response.body.pipeThrough(new TransformStream<Uint8Array, Uint8Array>({
      transform(chunk, controller) {
        received += chunk.byteLength;
        if (received > size) throw new ResultZipError(wrongSize);
        controller.enqueue(chunk);
        const now = performance.now();
        if (now - lastReport >= 100) {
          lastReport = now;
          onProgress({ filesDone, bytesDone: bytesDone + received });
        }
      },
    }), { signal });
    try {
      const entry = await zip.add(path, stream, { uncompressedSize: size });
      if (entry.uncompressedSize !== size) throw new ResultZipError(wrongSize);
    } catch (error) {
      // The writer can fail before reading any of the response.
      await stream.cancel().catch(() => undefined);
      throw error;
    }
    filesDone++;
    bytesDone += size;
    onProgress({ filesDone, bytesDone });
  }
  signal.throwIfAborted();
  await zip.add(downloadManifestName, manifest.stream(), { uncompressedSize: manifest.size });
  await zip.close();
}

export async function downloadResultZip(options: ResultZipOptions): Promise<'sent' | 'saved' | 'cancelled' | 'destination'> {
  const { signal, filename } = options;
  signal.throwIfAborted();
  const manifest = new Blob([options.manifest]);
  let handle: FileSystemFileHandle | null;
  try {
    handle = await pickDestination(options, manifest);
  } catch (error) {
    // Only the picker can report dismissal or lost activation after paging.
    // The same exceptions during writing or close mean the save failed.
    if (error instanceof Error && error.name === 'AbortError') return 'cancelled';
    if (error instanceof DOMException && error.name === 'SecurityError') return 'destination';
    throw error;
  }
  signal.throwIfAborted();
  const disk = handle ? await handle.createWritable() : null;
  const chunks: Uint8Array[] = [];
  let written = 0;
  const output = disk ?? new WritableStream<Uint8Array>({
    write(chunk) {
      written += chunk.byteLength;
      if (written > blobLimit) throw new ResultZipError(tooLarge);
      chunks.push(chunk);
    },
  });
  try {
    await writeArchive(output, manifest, options);
    signal.throwIfAborted();
    // Closing commits the temporary file. Only do so after the entire ZIP succeeds.
    await output.close();
    if (disk) return 'saved';
    signal.throwIfAborted();
    saveArtifactBlob(new Blob(chunks, { type: 'application/zip' }), filename);
    return 'sent';
  } catch (error) {
    await output.abort().catch(() => undefined);
    signal.throwIfAborted();
    throw error;
  }
}
