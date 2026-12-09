import { QueryClient, QueryClientProvider } from '@tanstack/react-query';
import { render, screen, waitFor, within } from '@testing-library/react';
import userEvent from '@testing-library/user-event';
import { afterEach, expect, it, vi } from 'vitest';
import GenomeBrowserPanel from './GenomeBrowserPanel';

const generation = 'artifactgen-' + 'a'.repeat(64);
const revision = 'artifactrev-' + 'b'.repeat(64);
const root = '/api/v1/runs/run-1/browser-tracks/pets';
const bytes = root + '/bytes/' + generation + '/' + revision;

function openPanel(viewerUrl: string | null, generationInPage = generation) {
  let prepared = false;
  const requests = vi.fn(async (input: RequestInfo | URL, options?: RequestInit) => {
    const path = String(input);
    if (path === '/api/v1/viewer-config') return Response.json({ viewer_url: viewerUrl });
    if (path === root + '/derivative' && options?.method === 'POST') {
      expect(JSON.parse(String(options.body))).toEqual({ generation, revision });
      prepared = true;
      return Response.json({ ok: true });
    }
    if (path !== '/api/v1/runs/run-1/browser-session') throw new Error('Unexpected request');
    const pet = {
      artifact_id: 'pets', label: 'PET records', name: 'pairs.bedpe', track_type: 'bedpe', role: 'interaction',
      source_form: 'display_derivative', revision, detail: 'Paired-end tags',
      content_format: prepared ? 'longrange' : null,
      preparation: prepared ? 'ready' : 'needed', content_path: prepared ? bytes : null,
      index_path: prepared ? bytes + '.tbi' : null,
    };
    return Response.json({
      ok: true, run_id: 'run-1', reference: { status: 'bound', assembly_label: 'hg38' },
      tracks: [pet,
        { ...pet, artifact_id: 'other', label: 'Different assembly', preparation: 'reference_mismatch', content_path: bytes },
        { ...pet, artifact_id: 'foreign', label: 'Foreign path', preparation: 'ready', content_path: 'https://elsewhere.invalid/data' },
      ],
      artifact_generation: generation, unavailable: [{ artifact_id: 'matrix', name: 'Matrix', detail: 'Unsupported format' }],
    });
  });
  vi.stubGlobal('fetch', requests);
  const client = new QueryClient();
  render(<QueryClientProvider client={client}><GenomeBrowserPanel runId="run-1" expectedGeneration={generationInPage} /></QueryClientProvider>);
  return { requests, client };
}

afterEach(() => { vi.unstubAllGlobals(); });

it('prepares the selected revision and offers only its same-origin data and index', async () => {
  const { requests } = openPanel(null);
  const prepare = await screen.findByRole('button', { name: 'Prepare track' });
  const row = within(prepare.closest('li')!);
  expect(row.getByText('Source format: bedpe')).toBeVisible();
  expect(row.queryByText(/Download format:/)).toBeNull();
  expect(screen.getByText('Preparation: reference mismatch')).toBeVisible();
  expect(screen.getByText(/Matrix · Unavailable/)).toBeVisible();
  expect(screen.queryByRole('link')).toBeNull();
  await userEvent.setup().click(prepare);
  expect(await screen.findByRole('link', { name: 'Download data' })).toHaveAttribute('href', location.origin + bytes);
  expect(row.getByText('Download format: longrange')).toBeVisible();
  expect(screen.getByRole('link', { name: 'Download index' })).toHaveAttribute('href', location.origin + bytes + '.tbi');
  expect(screen.getAllByRole('link')).toHaveLength(2);
  expect(requests.mock.calls.every(([url]) => String(url).startsWith('/api/v1/'))).toBe(true);
});

it.each([
  'javascript:void(0)', '//viewer.example', 'https://u:p@viewer.example', 'https://viewer.example/?token=x',
  location.origin + '/viewer', `http://${location.hostname}:8200/view`, `https://${location.hostname}./view`,
])(
  'hides an invalid external URL (%s)', async url => {
    const { client } = openPanel(url);
    await waitFor(() => expect(client.getQueryState(['viewer-config'])?.status).toBe('success'));
    expect(screen.queryByRole('link')).toBeNull();
  },
);

it('puts only the run identifier in a fragment and never contacts the sidecar on render', async () => {
  const { requests } = openPanel('https://viewer.example/lab/');
  const link = await screen.findByRole('link', { name: 'Open in external viewer' });
  expect(link).toHaveAttribute('href', 'https://viewer.example/lab/#run=run-1');
  expect(link).toHaveAttribute('rel', 'noopener noreferrer');
  expect(link).toHaveAttribute('referrerpolicy', 'no-referrer');
  expect(requests.mock.calls.every(([url]) => String(url).startsWith('/api/'))).toBe(true);
});

it('withholds actions when the displayed result generation has changed', async () => {
  openPanel(null, 'artifactgen-' + 'c'.repeat(64));
  expect(await screen.findByRole('alert')).toHaveTextContent('generation has changed');
  expect(within(document.body).queryByRole('button')).toBeNull();
});
