import { QueryClient, QueryClientProvider } from '@tanstack/react-query';
import { render, screen } from '@testing-library/react';
import { afterEach, expect, it, vi } from 'vitest';
import { ArchivedTrackViewer } from './ArchivedTrackViewer';
import { ARCHIVE_V1, EXPERIMENT_ID, PROJECT_ID, sealedTrack } from './archiveFixtures';
import { archivedContentPath } from './archiveView';

const request = { kind: 'ready', projectId: PROJECT_ID, experimentId: EXPERIMENT_ID, archiveVersionId: ARCHIVE_V1 } as const;
const path = archivedContentPath(sealedTrack(1));

function openArchive({ version = 1, status = 200, indexed = false, viewer = null }: {
  version?: 1 | 2; status?: number; indexed?: boolean; viewer?: string | null;
} = {}) {
  const track = sealedTrack(version, { has_index: indexed });
  const fetch = vi.fn(async (url: string, options?: RequestInit) => {
    if (url === '/api/v1/viewer-config') return Response.json({ viewer_url: viewer });
    if (url === path.slice(0, -'/content'.length)) return Response.json(track);
    if ((url === path || url === path + '.tbi') && options?.method === 'GET') {
      return status === 200 ? new Response('x', { status: 206 }) : new Response(null, { status });
    }
    throw new Error('Unexpected URL: ' + url);
  });
  vi.stubGlobal('fetch', fetch);
  render(<QueryClientProvider client={new QueryClient()}><ArchivedTrackViewer request={request} /></QueryClientProvider>);
  return fetch;
}

afterEach(() => { vi.unstubAllGlobals(); });

it('keeps the exact sealed version and checks the data and index before offering downloads', async () => {
  const fetch = openArchive({ indexed: true, viewer: 'http://viewer.example/track' });
  expect(await screen.findByRole('link', { name: 'Download data' })).toHaveAttribute('href', location.origin + path);
  expect(screen.getByRole('link', { name: 'Download index' })).toHaveAttribute('href', location.origin + path + '.tbi');
  expect(screen.getByText('Preparation: ready (sealed)')).toBeVisible();
  expect(await screen.findByRole('link', { name: 'Open in external viewer' })).toHaveAttribute('href',
    `http://viewer.example/track#project=${PROJECT_ID}&experiment=${EXPERIMENT_ID}&archive=${ARCHIVE_V1}`);
  for (const member of [path, path + '.tbi']) {
    expect(fetch).toHaveBeenCalledWith(member, expect.objectContaining({
      method: 'GET', mode: 'same-origin', redirect: 'error',
      headers: expect.objectContaining({ Range: 'bytes=0-0' }),
    }));
  }
  expect(fetch.mock.calls.every(([url]) => url.startsWith('/api/'))).toBe(true);
});

it('offers just the sealed data when there is no index or configured viewer', async () => {
  openArchive();
  await screen.findByRole('link', { name: 'Download data' });
  expect(screen.getAllByRole('link')).toHaveLength(1);
});

it.each([{ version: 2 as const }, { status: 403 }])('never falls back to another version on conflict or denial', async options => {
  openArchive(options);
  expect(await screen.findByRole('alert')).toHaveTextContent('No other version was opened');
  expect(screen.queryByRole('link')).toBeNull();
});
