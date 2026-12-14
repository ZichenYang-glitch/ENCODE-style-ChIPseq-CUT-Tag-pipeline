import { act, screen, within } from '@testing-library/react';
import userEvent from '@testing-library/user-event';
import { afterEach, expect, it, vi } from 'vitest';
import type { WorkflowListItem } from '../../api/generated/models';
import { renderWithProviders } from '../../test/test-utils';
import { CompatibleReferences } from './CompatibleReferences';

const workflow: WorkflowListItem = {
  workflow_id: 'alpha', version: '1', name: 'Example', engine: 'local', tier: 1,
  ready: true, reference_ready: true, offline_ready: true, hooks: [], draft: null,
};
const available = { name: 'Shared', reference_profile_revision_id: 'Rev-B.02', ready: true };
const unavailable = { ...available, reference_profile_revision_id: 'rev-a', ready: false };
const url = '/api/v1/workflows/alpha/reference-profiles';
const filterName = { name: 'Filter loaded references' };
const copyName = { name: 'Copy revision Rev-B.02' };

afterEach(() => {
  vi.restoreAllMocks();
  vi.unstubAllGlobals();
});

async function open(...responses: Response[]) {
  const user = userEvent.setup();
  const request = vi.fn();
  for (const response of responses) request.mockResolvedValueOnce(response);
  vi.stubGlobal('fetch', request);
  const { rerender } = renderWithProviders(<CompatibleReferences workflow={workflow} />);
  expect(request).not.toHaveBeenCalled();
  await user.click(screen.getByText('Compatible references'));
  const filter = await screen.findByRole('searchbox', filterName);
  return { user, request, filter, rerender };
}

it('keeps a local filter across continuation errors and finds a second-page revision without fetching on input', async () => {
  const { user, request, filter } = await open(
    Response.json({ profiles: [unavailable], next_cursor: '4', complete: false }),
    Response.json({}, { status: 503 }),
    Response.json({ profiles: [available], complete: true }),
  );
  await user.type(filter, ' b.02 ');
  expect(screen.getByText(/No matches in loaded references. Load more or clear the filter/)).toBeVisible();
  expect(request).toHaveBeenCalledTimes(1);
  await user.click(screen.getByRole('button', { name: 'Load more' }));
  expect(await screen.findByRole('alert')).toHaveTextContent('Could not load more references.');
  await user.click(screen.getByRole('button', { name: 'Retry' }));
  expect(await screen.findByText('Rev-B.02')).toBeVisible();
  expect(screen.queryByText('rev-a')).toBeNull();
  expect(screen.getByText('Showing 1 of 2 loaded · 1 available')).toBeVisible();
  await user.type(filter, 'missing');
  expect(screen.getByText('No matches in loaded references. Clear the filter.')).toBeVisible();
  expect(screen.queryByRole('button', { name: 'Load more' })).toBeNull();
  await user.tab();
  expect(screen.getByRole('button', { name: 'Clear filter' })).toHaveFocus();
  await user.keyboard('{Enter}');
  expect(filter).toHaveFocus();
  expect(filter).toHaveValue('');
  expect(screen.getAllByRole('listitem')).toHaveLength(2);
  expect(request.mock.calls.map(([path, init]) => [path, init.method])).toEqual([
    [url, 'GET'], [url + '?cursor=4', 'GET'], [url + '?cursor=4', 'GET'],
  ]);
});

it('matches names case-insensitively and copies only the exact available revision by keyboard', async () => {
  const { user, request, filter } = await open(Response.json({ profiles: [
    unavailable, available, { ...available, name: 'Other', reference_profile_revision_id: 'rev-c' },
  ] }));
  const write = vi.spyOn(navigator.clipboard, 'writeText').mockResolvedValue(undefined);
  await user.type(filter, 'sHAre');
  const rows = screen.getAllByRole('listitem');
  expect(rows).toHaveLength(2);
  expect(rows[0]).toHaveTextContent(/rev-a.*Unavailable/);
  expect(within(rows[0]).queryByRole('button')).toBeNull();
  within(rows[1]).getByRole('button', copyName).focus();
  await user.keyboard('{Enter}');
  expect(write).toHaveBeenCalledTimes(1);
  expect(write).toHaveBeenCalledWith('Rev-B.02');
  expect(await within(rows[1]).findByText('Revision copied.')).toBeVisible();
  expect(request).toHaveBeenCalledTimes(1);
});

it.each(['denied', 'missing'])('selects the full revision for manual copying when clipboard access is %s', async access => {
  const { user, request } = await open(Response.json({ profiles: [available] }));
  if (access === 'denied') vi.spyOn(navigator.clipboard, 'writeText').mockRejectedValue(new Error('denied'));
  else vi.spyOn(navigator as Partial<Navigator>, 'clipboard', 'get').mockReturnValueOnce(undefined);
  await user.click(screen.getByRole('button', copyName));
  expect(await screen.findByText(/Copy the revision manually/)).toBeVisible();
  const field = screen.getByRole('textbox', { name: 'Revision to copy' });
  expect(field).toHaveAttribute('readonly');
  expect(field).toHaveFocus();
  expect(field).toHaveValue('Rev-B.02');
  expect(field).toHaveProperty('selectionStart', 0);
  expect(field).toHaveProperty('selectionEnd', 'Rev-B.02'.length);
  expect(request).toHaveBeenCalledTimes(1);
});

it.each([{ version: '2' }, { workflow_id: 'beta' }])('resets the filter and copy feedback after changing %o', async change => {
  const page = { profiles: [available] };
  const { user, filter, rerender } = await open(Response.json(page), Response.json(page));
  await user.type(filter, 'Rev');
  await user.click(screen.getByRole('button', copyName));
  expect(await screen.findByText('Revision copied.')).toBeVisible();
  rerender(<CompatibleReferences workflow={{ ...workflow, ...change }} />);
  expect(await screen.findByRole('searchbox', filterName)).toHaveValue('');
  expect(screen.queryByText('Revision copied.')).toBeNull();
});

it('ignores a late clipboard failure after the filter changes without stealing focus', async () => {
  const { user, filter } = await open(Response.json({ profiles: [available] }));
  let deny!: () => void;
  vi.spyOn(navigator.clipboard, 'writeText').mockReturnValueOnce(new Promise<void>((_, reject) => { deny = reject; }));
  await user.click(screen.getByRole('button', copyName));
  await user.type(filter, 'Rev');
  await act(async () => deny());
  expect(filter).toHaveFocus();
  expect(screen.queryByText(/Clipboard unavailable/)).toBeNull();
});
