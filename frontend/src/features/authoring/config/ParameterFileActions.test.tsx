import type { RJSFSchema } from '@rjsf/utils';
import { act, render, screen } from '@testing-library/react';
import userEvent from '@testing-library/user-event';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { PLATFORM_AUTHORING_LIMITS } from '../../../contracts/schemaContract';
import { saveArtifactBlob } from '../../../domain/handoff/artifactDownload';
import { ParameterFileActions } from './ParameterFileActions';

vi.mock('../../../domain/handoff/artifactDownload', () => ({ saveArtifactBlob: vi.fn() }));

const schema: RJSFSchema = {
  type: 'object',
  properties: {
    mode: { allOf: [{ type: 'string', enum: ['fast', 'full', 'old'] }, { enum: ['fast', 'full'] }], default: 'fast' },
    enabled: { type: 'boolean', default: true },
    count: { type: 'integer', minimum: 0 },
    note: { type: 'string' },
    title: { type: 'string' },
    resource: { type: 'string', format: 'file-path' },
    selected: { allOf: [{ type: 'string', format: 'file-path' }, { enum: ['local.txt'] }] },
    section: { type: 'object' },
    threshold: { type: 'number', default: 0.5 },
    version: { type: 'string', readOnly: true },
  },
  'x-helixweave-parameters': [
    { name: 'mode', group: 'Basic', status: 'editable', choices: ['fast', 'full', 'old'] },
    { name: 'genome', group: 'Reference', status: 'reference' },
    { name: 'input', group: 'Files', status: 'managed' },
    { name: 'unit', group: 'Basic', status: 'fixed' },
    { name: 'advanced', group: 'Other', status: 'unmapped' },
    { name: 'metadataOnly', group: 'Other', status: 'editable' },
  ],
};

const jsonFile = (contents: BlobPart) => new File([contents], 'nf-params.json', { type: 'application/json' });

async function choose(contents: string | Blob) {
  await userEvent.upload(screen.getByLabelText('nf-params.json'), jsonFile(contents));
  return screen.findByRole('dialog', { name: 'Review nf-params.json' });
}

const apply = () => screen.getByRole('button', { name: 'Apply changes' });

describe('consecutive parameter file selections', () => {
  const first = '{"count":93}';
  const latest = '{"count":0}';

  afterEach(() => { vi.restoreAllMocks(); });

  async function selectBoth(second: BlobPart = latest) {
    const readers: FileReader[] = [];
    vi.spyOn(FileReader.prototype, 'readAsArrayBuffer').mockImplementation(function (this: FileReader) {
      readers.push(this);
    });
    const onApply = vi.fn();
    render(<ParameterFileActions schema={schema} value={{ count: 2, note: 'keep' }} onApply={onApply} disabled={false} />);
    const input = screen.getByLabelText('nf-params.json');
    const file = jsonFile(second);
    await userEvent.upload(input, jsonFile(first));
    await userEvent.upload(input, file);
    return { readers, onApply, input, file };
  }

  function finish(reader: FileReader, source: string | null) {
    if (source !== null) Object.defineProperty(reader, 'result', { value: new TextEncoder().encode(source).buffer });
    act(() => {
      reader.dispatchEvent(new ProgressEvent(source === null ? 'error' : 'load'));
      reader.dispatchEvent(new ProgressEvent('loadend'));
    });
  }

  it.each([['success', first], ['failure', null]])('ignores a late %s and applies only the last selection', async (_, late) => {
    const { readers, onApply } = await selectBoth();
    finish(readers[1], latest);
    expect(screen.getByRole('dialog')).toHaveTextContent('count · Overwrite 2 → 0');
    finish(readers[0], late);
    expect(screen.queryByRole('alert')).toBeNull();
    expect(screen.getByRole('dialog')).toHaveTextContent('count · Overwrite 2 → 0');
    expect(onApply).not.toHaveBeenCalled();
    await userEvent.click(apply());
    expect(onApply).toHaveBeenCalledTimes(1);
    expect(onApply).toHaveBeenCalledWith({ count: 0, note: 'keep' });
  });

  it('rejects an oversized replacement before reading it and discards the earlier file', async () => {
    const { readers, onApply } = await selectBoth(new Uint8Array(PLATFORM_AUTHORING_LIMITS.max_request_bytes + 1));
    expect(readers).toHaveLength(1);
    finish(readers[0], first);
    expect(screen.getByRole('alert')).toHaveTextContent('2 MiB');
    expect(apply()).toBeDisabled();
    expect(onApply).not.toHaveBeenCalled();
  });

  it('keeps a read error for the latest file without offering the earlier values', async () => {
    const { readers, onApply } = await selectBoth();
    finish(readers[1], null);
    finish(readers[0], first);
    expect(screen.getByRole('alert')).toHaveTextContent('Could not read');
    expect(apply()).toBeDisabled();
    expect(onApply).not.toHaveBeenCalled();
  });

  it('clears a preview that finished while the next file was being chosen', async () => {
    const onApply = vi.fn();
    render(<ParameterFileActions schema={schema} value={{}} onApply={onApply} disabled={false} />);
    await choose(first);
    await userEvent.upload(screen.getByLabelText('nf-params.json'), jsonFile('[]'));
    expect(await screen.findByRole('alert')).toHaveTextContent('JSON object');
    expect(apply()).toBeDisabled();
    expect(onApply).not.toHaveBeenCalled();
  });

  it.each(['Cancel', 'Close dialog'])('stays closed after %s and accepts the same file again', async name => {
    const { readers, onApply, input, file } = await selectBoth();
    finish(readers[1], latest);
    await userEvent.click(screen.getByRole('button', { name }));
    finish(readers[0], first);
    expect(screen.queryByRole('dialog')).toBeNull();
    await userEvent.upload(input, file);
    finish(readers[2], latest);
    expect(screen.getByRole('dialog')).toHaveTextContent('count · Overwrite 2 → 0');
    expect(onApply).not.toHaveBeenCalled();
  });
});

describe('ParameterFileActions', () => {
  it('previews changes, skips invalid or unavailable values and merges only after confirmation', async () => {
    const onApply = vi.fn();
    const value = { mode: 'full', threshold: 0.7, note: 'local', section: { keep: true } };
    render(<ParameterFileActions schema={schema} value={value} onApply={onApply} disabled={false} />);
    const dialog = await choose(JSON.stringify({
      mode: 'fast', enabled: false, count: -1, section: { keep: false }, note: '/private/location',
      version: 'v2', input: '/private/sample', genome: '/private/genome', unit: 'bases', advanced: true, selected: 'local.txt',
      metadataOnly: true, removed: 'secret', ['__proto__']: 1, prototype: true, constructor: 'x', toString: 2,
    }));
    expect(dialog).toHaveTextContent('mode · Overwrite "full" → "fast"');
    expect(dialog).toHaveTextContent('enabled · New false');
    expect(dialog).toHaveTextContent('count · Invalid');
    expect(dialog).toHaveTextContent('genome · Read-only · rebind');
    expect(dialog).toHaveTextContent('selected · Read-only · rebind the file');
    expect(dialog).toHaveTextContent('input · Read-only · managed');
    expect(dialog).toHaveTextContent('unit · Read-only · fixed');
    expect(dialog).toHaveTextContent('advanced · Unavailable');
    expect(dialog).toHaveTextContent('metadataOnly · Unknown');
    expect(dialog).toHaveTextContent('__proto__ · Invalid');
    expect(dialog).not.toHaveTextContent(/private|secret/);
    expect(onApply).not.toHaveBeenCalled();
    await userEvent.click(apply());
    expect(onApply).toHaveBeenCalledTimes(1);
    expect(onApply).toHaveBeenCalledWith({ ...value, mode: 'fast', enabled: false });
    expect(screen.queryByRole('dialog')).toBeNull();
  });

  it('round-trips explicit defaults, false and zero without filling unset fields or exporting private values', async () => {
    const onApply = vi.fn();
    const portable = { mode: 'fast', enabled: false, count: 0, title: 'A/B' };
    const value = { ...portable, resource: 'sample.fa', selected: 'local.txt', note: 'C:\\private\\data', version: 'v2', genome: 'local', removed: true, section: { keep: true } };
    const { rerender } = render(<ParameterFileActions schema={schema} value={value} onApply={onApply} disabled={false} />);
    await userEvent.click(screen.getByRole('button', { name: 'Export JSON' }));
    const [blob, filename] = vi.mocked(saveArtifactBlob).mock.calls[0];
    expect(filename).toBe('nf-params.json');
    rerender(<ParameterFileActions schema={schema} value={{}} onApply={onApply} disabled={false} />);
    expect(await choose(blob)).toHaveTextContent('4 to apply · 0 skipped');
    await userEvent.click(apply());
    expect(onApply).toHaveBeenCalledWith(portable);
  });

  it('keeps the draft when values are unsupported, unchanged, cancelled or stale', async () => {
    const props = { schema, value: { mode: 'full', count: 2 }, onApply: vi.fn(), disabled: false };
    const { rerender } = render(<ParameterFileActions {...props} />);
    const dialog = await choose('{"mode":"old","count":2}');
    expect(dialog).toHaveTextContent('mode · Invalid value for this Pack · "old"');
    expect(dialog).toHaveTextContent('count · Unchanged');
    expect(apply()).toBeDisabled();
    await userEvent.click(screen.getByRole('button', { name: 'Cancel' }));
    await choose('{"count":0}');
    rerender(<ParameterFileActions {...props} disabled />);
    expect(apply()).toBeDisabled();
    rerender(<ParameterFileActions {...props} schema={{ type: 'object' }} />);
    expect(apply()).toBeDisabled();
    rerender(<ParameterFileActions {...props} value={{ ...props.value, count: 3 }} />);
    expect(screen.getByRole('alert')).toHaveTextContent('draft changed');
    expect(apply()).toBeDisabled();
    await userEvent.keyboard('{Escape}');
    expect(props.onApply).not.toHaveBeenCalled();
  });

  it.each(['count: 2', '[]', '{"count":1,"count":0}', '{"count":9007199254740993}', '{"count":1e-400}'])(
    'refuses ambiguous or lossy input %s', async source => {
      render(<ParameterFileActions schema={schema} value={{}} onApply={vi.fn()} disabled={false} />);
      await choose(source);
      expect(screen.getByRole('alert')).toHaveTextContent('JSON object');
      expect(apply()).toBeDisabled();
    },
  );
});
