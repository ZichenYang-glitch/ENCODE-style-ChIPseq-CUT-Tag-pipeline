// @vitest-environment node
import { BlobReader, Uint8ArrayWriter, ZipReader } from '@zip.js/zip.js/index-native.js';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { saveArtifactBlob } from './artifactDownload';
import { downloadResultZip, ResultZipError } from './resultZip';

vi.mock('./artifactDownload', () => ({ saveArtifactBlob: vi.fn() }));

function file(id: string, size: number) {
  return {
    path: `results/${id}.dat`,
    artifact: {
      artifact_id: id, generation_id: 'gen-1', size_bytes: size, filename: 'data.dat',
      role: 'output', entity_level: 'run', unit: 'count', scaling: 'none', protocol: 'unknown',
    },
  };
}

function download(...files: ReturnType<typeof file>[]) {
  const controller = new AbortController();
  const requests = vi.fn<Parameters<typeof fetch>, Promise<Response>>();
  vi.stubGlobal('fetch', requests);
  const options = {
    runId: 'run-1', generationId: 'gen-1', filename: 'results.zip',
    files, manifest: '{"title":"合计"}', signal: controller.signal, onProgress: vi.fn(),
  };
  return { controller, options, requests };
}

afterEach(() => {
  vi.clearAllMocks();
  vi.unstubAllGlobals();
  vi.unstubAllEnvs();
});

describe('result ZIP download', () => {
  it('stores exact pinned bytes, empty files and the UTF-8 manifest with valid CRCs', async () => {
    vi.stubEnv('VITE_API_BASE_URL', '/prefix/');
    const { options, requests } = download({ ...file('a', 3), path: 'samples/A B/(2) file.bw' }, file('b', 0));
    const bytes = new Uint8Array([255, 0, 17]);
    requests.mockResolvedValueOnce(new Response(bytes)).mockResolvedValueOnce(new Response(''));

    await expect(downloadResultZip(options)).resolves.toBe('sent');
    expect(requests.mock.calls.map(([url]) => url)).toEqual([
      '/prefix/api/v1/runs/run-1/artifacts/a/download?generation_id=gen-1',
      '/prefix/api/v1/runs/run-1/artifacts/b/download?generation_id=gen-1',
    ]);
    expect(requests.mock.calls[0][1]).toMatchObject({ signal: options.signal, credentials: 'same-origin' });
    expect(options.onProgress).toHaveBeenCalledWith({ filesDone: 1, bytesDone: 3 });
    expect(options.onProgress).toHaveBeenLastCalledWith({ filesDone: 2, bytesDone: 3 });
    expect(saveArtifactBlob).toHaveBeenCalledTimes(1);
    const [blob, filename] = vi.mocked(saveArtifactBlob).mock.calls[0];
    expect(filename).toBe(options.filename);
    expect(blob.type).toBe('application/zip');
    const zip = new ZipReader(new BlobReader(blob), { useWebWorkers: false });
    const content = new Map<string, Uint8Array>();
    for (const entry of await zip.getEntries()) {
      if (entry.directory) throw new Error('Unexpected directory');
      expect(entry.compressionMethod).toBe(0);
      content.set(entry.filename, await entry.getData(new Uint8ArrayWriter(), { checkSignature: true }));
    }
    await zip.close();
    expect(content).toEqual(new Map([
      ['samples/A B/(2) file.bw', bytes], ['results/b.dat', new Uint8Array()],
      ['download-manifest.json', new TextEncoder().encode(options.manifest)],
    ]));
  });

  it.each(['', 'xx'])('stops the whole ZIP on a wrong-size response %j', async (body) => {
    const { options, requests } = download(file('a', 1), file('b', 1), file('c', 1));
    requests.mockResolvedValueOnce(new Response('a')).mockResolvedValueOnce(new Response(body));
    await expect(downloadResultZip(options)).rejects.toThrow('File size differs');
    expect(requests).toHaveBeenCalledTimes(2);
    expect(saveArtifactBlob).not.toHaveBeenCalled();
  });

  it.each([401, 403, 404, 410, 500, 206])('rejects HTTP %i without exposing the body', async (status) => {
    const { options, requests } = download(file('a', 7));
    requests.mockResolvedValueOnce(new Response('private', { status }));
    const result = downloadResultZip(options);
    await expect(result).rejects.toBeInstanceOf(ResultZipError);
    await expect(result).rejects.toMatchObject({
      message: expect.not.stringContaining('private'),
      unavailableId: [500, 206].includes(status) ? undefined : 'a',
    });
    expect(saveArtifactBlob).not.toHaveBeenCalled();
  });

  it('refuses oversized selections before fetching without direct disk support', async () => {
    const { options, requests } = download(file('a', 128 * 1024 ** 2));
    await expect(downloadResultZip(options)).rejects.toThrow('128 MiB');
    expect(requests).not.toHaveBeenCalled();
  });

  it('discards the pending disk write when the next file has no body', async () => {
    const { options, requests } = download(file('a', 1), file('b', 5 * 1024 ** 3));
    const abort = vi.fn();
    const close = vi.fn();
    vi.stubGlobal('showSaveFilePicker', async () => ({ createWritable: () => new WritableStream({ abort, close }) }));
    requests.mockResolvedValueOnce(new Response('a')).mockResolvedValueOnce(new Response(null));
    await expect(downloadResultZip(options)).rejects.toThrow('Could not read a complete file');
    expect(abort).toHaveBeenCalledTimes(1);
    expect(close).not.toHaveBeenCalled();
    expect(saveArtifactBlob).not.toHaveBeenCalled();
  });

  it('opens the picker synchronously and aborts the disk write and current stream on cancel', async () => {
    const { options, requests, controller } = download(file('large', 5 * 1024 ** 3), file('b', 2));
    const abort = vi.fn();
    const close = vi.fn();
    const cancel = vi.fn();
    const picker = vi.fn().mockResolvedValue({ createWritable: () => new WritableStream({ abort, close }) });
    vi.stubGlobal('showSaveFilePicker', picker);
    requests.mockResolvedValueOnce(new Response(new ReadableStream({
      start(stream) { stream.enqueue(new Uint8Array([1])); },
      cancel,
    })));
    options.onProgress.mockImplementationOnce(() => controller.abort());

    const result = downloadResultZip(options);
    expect(picker).toHaveBeenCalledWith({ suggestedName: options.filename });
    await expect(result).rejects.toMatchObject({ name: 'AbortError' });
    expect(requests).toHaveBeenCalledTimes(1);
    expect(cancel).toHaveBeenCalledTimes(1);
    expect(abort).toHaveBeenCalledTimes(1);
    expect(close).not.toHaveBeenCalled();
    expect(saveArtifactBlob).not.toHaveBeenCalled();
  });
});
