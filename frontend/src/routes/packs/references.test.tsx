import { act, screen, within } from '@testing-library/react';
import userEvent from '@testing-library/user-event';
import { Link, Route, Routes } from 'react-router-dom';
import { afterEach, beforeEach, expect, it, vi } from 'vitest';
import { renderWithProviders } from '../../test/test-utils';
import { PackDetailPage } from './detail';

const request = vi.fn();
const base = '/api/v1/workflows/alpha';
const references = base + '/reference-profiles';
const profile = { name: 'Shared', reference_profile_revision_id: 'rev-1', ready: true };

function detail(id: string, readOnly = false) {
  return Response.json({
    environment: { container_ready: 1, container_total: 1, reference_ready: true, issues: [] },
    workflow: { workflow_id: id, name: id, version: '1', hooks: [], tier: 1, ready: !readOnly,
      readiness_reasons: readOnly ? ['PACK_READ_ONLY'] : [] },
  });
}

beforeEach(() => {
  vi.stubGlobal('fetch', request.mockReset().mockResolvedValueOnce(detail('alpha')));
});

afterEach(() => { vi.unstubAllGlobals(); });

async function openReferences() {
  renderWithProviders(<>
    <Link to="/workflows/beta">Switch Pack</Link>
    <Routes><Route path="/workflows/:workflowId" element={<PackDetailPage />} /></Routes>
  </>, { route: '/workflows/alpha' });
  const toggle = await screen.findByText('Compatible references');
  expect(request).toHaveBeenCalledTimes(1);
  await userEvent.click(toggle);
}

it('reads only on expansion and distinguishes long, identically named revisions by availability', async () => {
  const name = 'Ref'.repeat(42);
  let finish!: (response: Response) => void;
  request.mockReturnValueOnce(new Promise<Response>(resolve => { finish = resolve; }));
  await openReferences();
  expect(await screen.findByText('Loading compatible references…')).toBeVisible();
  finish(Response.json({ profiles: [
    { ...profile, name, path: '/private/root' },
    { ...profile, name, reference_profile_revision_id: 'rev-2', ready: false },
  ] }));
  const list = await screen.findByRole('list', { name: 'Compatible references for alpha' });
  const rows = within(list).getAllByRole('listitem');
  expect(within(list).getAllByText(name)).toHaveLength(2);
  expect(rows[0]).toHaveTextContent(/rev-1.*Available/);
  expect(rows[1]).toHaveTextContent(/rev-2.*Unavailable/);
  expect(screen.getByText('2 loaded · 1 available')).toBeVisible();
  expect(screen.queryByText(/private/)).toBeNull();
  expect(screen.queryByRole('button', { name: 'Load more' })).toBeNull();
  expect(request.mock.calls.map(([url, init]) => [url, init.method])).toEqual([[base, 'GET'], [references, 'GET']]);
});

it('retries only the failed continuation, preserving the exact cursor and previous page', async () => {
  const cursor = '9007199254740993';
  request.mockResolvedValueOnce(Response.json({ profiles: [profile], next_cursor: cursor, complete: false }))
    .mockResolvedValueOnce(Response.json({ detail: 'Error at /private/root' }, { status: 503 }))
    .mockResolvedValueOnce(Response.json({ profiles: [{ ...profile, reference_profile_revision_id: 'rev-2' }], next_cursor: null, complete: true }));
  await openReferences();
  await userEvent.click(await screen.findByRole('button', { name: 'Load more' }));
  expect(await screen.findByRole('alert')).toHaveTextContent('Could not load more references.');
  expect(screen.queryByText(/private/)).toBeNull();
  expect(screen.getByText('rev-1')).toBeVisible();
  await userEvent.click(screen.getByRole('button', { name: 'Retry' }));
  expect(await screen.findByText('rev-2')).toBeVisible();
  expect(screen.getAllByRole('listitem')).toHaveLength(2);
  expect(screen.queryByRole('button', { name: 'Load more' })).toBeNull();
  const next = references + '?cursor=' + cursor;
  expect(request.mock.calls.map(([url]) => url)).toEqual([base, references, next, next]);
});

it('drops an in-flight continuation and starts a read-only Pack collapsed with its own empty page', async () => {
  let finish!: (response: Response) => void;
  request.mockResolvedValueOnce(Response.json({ profiles: [profile], complete: false, next_cursor: '4' }))
    .mockReturnValueOnce(new Promise<Response>(resolve => { finish = resolve; }))
    .mockResolvedValueOnce(detail('beta', true))
    .mockResolvedValueOnce(Response.json({ profiles: [], complete: true, next_cursor: null }));
  await openReferences();
  await userEvent.click(await screen.findByRole('button', { name: 'Load more' }));
  expect(await screen.findByRole('button', { name: 'Loading…' })).toBeDisabled();
  const signal = request.mock.calls[2][1].signal;
  await userEvent.click(screen.getByText('Switch Pack'));
  expect(await screen.findByText('Read only')).toBeVisible();
  expect(signal.aborted).toBe(true);
  expect(request).toHaveBeenCalledTimes(4);
  expect(screen.queryByText('rev-1')).toBeNull();
  const toggle = screen.getByText('Compatible references');
  expect(toggle.closest('details')).not.toHaveAttribute('open');
  await userEvent.click(toggle);
  expect(await screen.findByText('No reference revisions are listed in this preview.')).toBeVisible();
  await act(async () => finish(Response.json({ profiles: [{ ...profile, name: 'Late' }] })));
  expect(screen.queryByText(/Late|Shared|New Run/)).toBeNull();
  expect(request).toHaveBeenLastCalledWith('/api/v1/workflows/beta/reference-profiles', expect.objectContaining({ method: 'GET' }));
});

it.each([
  ['a path in the name', { profiles: [{ ...profile, name: '/private/root' }] }],
  ['a path in the revision', { profiles: [{ ...profile, reference_profile_revision_id: 'C:\\private\\file' }] }],
  ['a missing continuation', { profiles: [], complete: false, next_cursor: null }],
] as const)('shows a safe, retryable error for %s', async (_, page) => {
  request.mockResolvedValueOnce(Response.json(page)).mockResolvedValueOnce(Response.json({ profiles: [profile] }));
  await openReferences();
  expect(await screen.findByRole('alert')).toHaveTextContent('Could not load compatible references.');
  expect(screen.queryByText(/private|No compatible/)).toBeNull();
  await userEvent.click(screen.getByRole('button', { name: 'Retry' }));
  expect(await screen.findByText('rev-1')).toBeVisible();
});

it.each([
  ['a repeated cursor', Response.json({ profiles: [], next_cursor: '4', complete: false })],
  ['a duplicate revision', Response.json({ profiles: [profile], next_cursor: null, complete: true })],
  ['revoked access', Response.json({ detail: 'Denied' }, { status: 403 })],
] as const)('stops pagination and hides stale data on %s', async (_, response) => {
  request.mockResolvedValueOnce(Response.json({ profiles: [profile], next_cursor: '4', complete: false }))
    .mockResolvedValueOnce(response);
  await openReferences();
  await userEvent.click(await screen.findByRole('button', { name: 'Load more' }));
  expect(await screen.findByRole('alert')).toBeVisible();
  expect(screen.queryByText('rev-1')).toBeNull();
  expect(screen.queryByRole('button', { name: 'Load more' })).toBeNull();
  expect(request).toHaveBeenCalledTimes(3);
});
