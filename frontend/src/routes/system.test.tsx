import { QueryClientProvider } from '@tanstack/react-query';
import { render, screen, waitFor, within } from '@testing-library/react';
import userEvent from '@testing-library/user-event';
import { afterEach, expect, it, vi } from 'vitest';
import { fetchSessionState } from '../api/authClient';
import { AuthProvider, sessionKey } from '../app/auth';
import { createTestQueryClient } from '../test/test-utils';
import { SystemPage } from './system';

const admin = { user_id: 'a1', username: 'lab-admin', role: 'admin' };
const member = { user_id: 'm1', username: 'lab-member', role: 'member' };
const session = { ok: true, authenticated: true, setup_required: false, principal: admin };

afterEach(() => {
  vi.unstubAllGlobals();
  vi.mocked(fetchSessionState).mockReset();
});

function openSystem(...responses: Response[]) {
  const requests = vi.fn(async (url: string, _init: RequestInit) => {
    if (url === '/api/v1/workflows/') return Response.json({ workflows: [], environment: { issues: [] } });
    return responses.shift();
  });
  vi.stubGlobal('fetch', requests);
  vi.mocked(fetchSessionState).mockResolvedValue(session);
  const client = createTestQueryClient();
  client.setQueryData(sessionKey, session);
  render(<QueryClientProvider client={client}><AuthProvider><SystemPage /></AuthProvider></QueryClientProvider>);
  return {
    user: userEvent.setup(),
    accountCalls: () => requests.mock.calls.filter(([url]) => url.startsWith('/api/v1/auth/accounts')),
  };
}

it('refreshes a promoted target after a 403 without retrying the write or exposing the error body', async () => {
  const { user, accountCalls } = openSystem(
    Response.json({ accounts: [admin, member] }),
    Response.json({ issues: [{ code: 'SCOPE_INSUFFICIENT', message: 'private details' }] }, { status: 403 }),
    Response.json({ accounts: [admin, { ...member, role: 'admin' }] }),
  );
  await user.click(await screen.findByRole('button', { name: 'Disable' }));
  const dialog = within(screen.getByRole('dialog'));
  expect(dialog.getByText(/revokes all sessions and tokens/)).toBeVisible();
  await user.click(dialog.getByRole('button', { name: 'Disable' }));
  expect(await screen.findByRole('alert')).toHaveTextContent('Access denied');
  await waitFor(() => expect(screen.queryByRole('group', { name: 'Actions for lab-member' })).toBeNull());
  expect(screen.getByText('lab-member')).toBeVisible();
  expect(screen.queryByText(/private details/)).toBeNull();
  expect(accountCalls().map(([, init]) => init.method)).toEqual(['GET', 'POST', 'GET']);
});

it('drops the dialog and list if the session recheck returns a member', async () => {
  const { user, accountCalls } = openSystem(
    Response.json({ accounts: [admin, member] }), Response.json({}, { status: 403 }),
  );
  vi.mocked(fetchSessionState).mockResolvedValue({ ...session, principal: { ...admin, role: 'member' } });
  await user.click(await screen.findByRole('button', { name: 'Reset password' }));
  const dialog = within(screen.getByRole('dialog'));
  await user.type(dialog.getByLabelText('New password'), 'synthetic-reset');
  await user.click(dialog.getByRole('button', { name: 'Reset password' }));
  expect(await screen.findByText('lab-admin · member')).toBeVisible();
  expect(screen.queryByRole('region', { name: 'Members' })).toBeNull();
  expect(screen.queryByRole('dialog')).toBeNull();
  expect(accountCalls().map(([, init]) => init.method)).toEqual(['GET', 'POST']);
});

it('lets an admin retry a list failure and discards the password and conflict on cancel', async () => {
  const { user } = openSystem(
    Response.json({}, { status: 503 }), Response.json({ accounts: [admin] }), Response.json({}, { status: 409 }),
  );
  await user.click(await screen.findByRole('button', { name: 'Retry' }));
  const create = await screen.findByRole('button', { name: 'Create member' });
  await user.click(create);
  const dialog = within(screen.getByRole('dialog'));
  await user.type(dialog.getByLabelText('Username'), admin.username);
  await user.type(dialog.getByLabelText('New password'), 'synthetic-create');
  await user.click(dialog.getByRole('button', { name: 'Create member' }));
  expect(await dialog.findByRole('alert')).toHaveTextContent('already in use');
  await user.click(dialog.getByRole('button', { name: 'Cancel' }));
  expect(screen.queryByRole('alert')).toBeNull();
  await user.click(create);
  expect(screen.getByLabelText('New password')).toHaveValue('');
});
