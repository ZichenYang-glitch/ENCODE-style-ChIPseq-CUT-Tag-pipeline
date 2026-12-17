import { useState, type FormEvent } from 'react';
import { useQuery, useQueryClient } from '@tanstack/react-query';
import { UserPlus } from 'lucide-react';
import type { SessionState } from '../../api/authClient';
import { ApiError } from '../../api/fetcher';
import {
  createMemberAccount, listAccounts, resetAccountPassword, revokeAccountSessions, setAccountStatus,
} from '../../api/generated/auth/auth';
import type { AuthPrincipal } from '../../api/generated/models';
import { sessionKey } from '../../app/auth';
import { StatusPill } from '../../components/scientific/StatusPill';
import { Button } from '../../components/ui/button';
import { Dialog, DialogContent, DialogDescription, DialogTitle } from '../../components/ui/dialog';
import { Panel, PanelHeader } from '../../components/ui/panel';

type Action = { kind: 'create' } | { kind: 'enable' | 'disable' | 'reset' | 'revoke'; member: AuthPrincipal };

const labels = {
  create: 'Create member', enable: 'Enable', disable: 'Disable', reset: 'Reset password', revoke: 'Revoke sessions',
};

const descriptions = {
  create: 'This account will have member access.',
  enable: 'The member can sign in again. Previous sessions and tokens stay revoked.',
  disable: 'This blocks sign-in and revokes all sessions and tokens for this member.',
  reset: 'The new password replaces the current one and revokes all sessions and tokens for this member.',
  revoke: 'This signs the member out on all devices and revokes their tokens. The password stays the same.',
};

async function submitAction(action: Action, fields: FormData) {
  switch (action.kind) {
    case 'create': {
      const username = String(fields.get('username'));
      await createMemberAccount({ username, password: String(fields.get('password')) });
      return `Created member ${username}.`;
    }
    case 'reset':
      await resetAccountPassword(action.member.user_id, { password: String(fields.get('password')) });
      return `Password reset for ${action.member.username}.`;
    case 'revoke':
      await revokeAccountSessions(action.member.user_id);
      return `Revoked sessions and tokens for ${action.member.username}.`;
    case 'disable':
    case 'enable':
      await setAccountStatus(action.member.user_id, { disabled: action.kind === 'disable' });
      return `${action.kind === 'disable' ? 'Disabled' : 'Enabled'} ${action.member.username}.`;
  }
}

export function MembersPanel({ adminId }: { adminId: string }) {
  const client = useQueryClient();
  const queryKey = ['accounts', adminId];
  const accounts = useQuery({
    queryKey, queryFn: ({ signal }) => listAccounts({ signal }), retry: false, gcTime: 0,
  });
  const [selection, setSelection] = useState<Action | null>(null);
  const [pending, setPending] = useState(false);
  const [error, setError] = useState('');
  const [success, setSuccess] = useState('');

  // A list refresh can change a member's role while a confirmation is open.
  const action = selection && selection.kind !== 'create' && !accounts.data?.accounts.some(
    account => account.user_id === selection.member.user_id && account.role === 'member',
  ) ? null : selection;

  function selectAction(next: Action | null) {
    setSelection(next);
    setError('');
    setSuccess('');
  }

  async function submit(event: FormEvent<HTMLFormElement>) {
    event.preventDefault();
    if (!action || pending || !accounts.isSuccess || accounts.isFetching) return;
    setPending(true);
    setError('');
    try {
      // Keep passwords out of component state and the mutation cache.
      setSuccess(await submitAction(action, new FormData(event.currentTarget)));
      setSelection(null);
      await client.invalidateQueries({ queryKey });
    } catch (cause) {
      if (cause instanceof ApiError && (cause.status === 403 || cause.status === 401)) {
        setSelection(null);
        setError('Access denied. Check your session and the current member role.');
        await client.invalidateQueries({ queryKey: sessionKey });
        // Session observers may still be rendering the previous admin.
        const session = client.getQueryState<SessionState>(sessionKey);
        const principal = session?.data?.principal;
        if (session?.status === 'success' && session.data?.authenticated &&
            principal?.role === 'admin' && principal.user_id === adminId) {
          await client.invalidateQueries({ queryKey });
        }
      } else if (cause instanceof ApiError && cause.status === 409 && action.kind === 'create') {
        setError('That username is already in use. Choose another one.');
      } else if (cause instanceof ApiError && cause.code === 'INVALID_PASSWORD') {
        setError('Password length must be between 8 and 1,024 bytes.');
      } else {
        setError('Could not confirm this change. Check the account before trying again.');
      }
    } finally {
      setPending(false);
    }
  }

  const busy = pending || accounts.isFetching;
  return (
    <Panel aria-label="Members" className="@container">
      <PanelHeader title="Members" actions={
        <Button size="sm" variant="primary" disabled={busy || !accounts.isSuccess} onClick={() => selectAction({ kind: 'create' })}>
          <UserPlus size={15} aria-hidden /> Create member
        </Button>
      }>
        <p className="mt-1 max-w-40 text-xs text-ink-muted @md:max-w-none">The lab maintainer manages admins locally.</p>
      </PanelHeader>
      {success && <p className="notice notice-success m-3" role="status">{success}</p>}
      {!action && error && <p className="notice notice-error m-3" role="alert">{error}</p>}
      {accounts.isPending ? (
        <p className="p-4 text-sm text-ink-muted" role="status">Loading members…</p>
      ) : accounts.isError ? (
        <div className="flex items-center gap-3 p-4">
          <p className="text-sm text-status-failed" role="alert">Could not load members.</p>
          <Button size="sm" disabled={busy} onClick={() => void accounts.refetch()}>Retry</Button>
        </div>
      ) : (
        <ul className="divide-y divide-border-hairline">
          {accounts.data.accounts.map(member => (
            <li key={member.user_id} className="grid grid-cols-[minmax(0,1fr)_4rem_5rem] items-center gap-2 px-3.5 py-2.5 @2xl:grid-cols-[minmax(0,1fr)_5rem_6rem_21rem]">
              <span className="min-w-0 font-medium">
                <code className="text-[13px]">{member.username}</code>
                {member.user_id === adminId && <span className="ml-2 text-xs text-ink-muted">(you)</span>}
              </span>
              <span className="text-xs capitalize text-ink-muted">{member.role}</span>
              <StatusPill status={member.disabled ? 'UNKNOWN' : 'READY'} label={member.disabled ? 'Disabled' : 'Enabled'} />
              {member.role === 'member' && member.user_id !== adminId && (
                <div role="group" aria-label={`Actions for ${member.username}`}
                  className="col-span-full flex flex-wrap gap-1 @2xl:col-span-1 @2xl:justify-end">
                  <Button size="sm" variant="ghost" disabled={busy} onClick={() => selectAction({ kind: 'reset', member })}>Reset password</Button>
                  <Button size="sm" variant="ghost" disabled={busy} onClick={() => selectAction({ kind: 'revoke', member })}>Revoke sessions</Button>
                  <Button size="sm" variant={member.disabled ? 'secondary' : 'danger'} disabled={busy}
                    onClick={() => selectAction({ kind: member.disabled ? 'enable' : 'disable', member })}>
                    {member.disabled ? 'Enable' : 'Disable'}
                  </Button>
                </div>
              )}
            </li>
          ))}
        </ul>
      )}

      {action && accounts.isSuccess && (
        <Dialog open onOpenChange={open => { if (!open && !pending) selectAction(null); }}>
          <DialogContent className="w-[min(28rem,calc(100vw-2rem))]">
            <DialogTitle>
              {labels[action.kind]}{action.kind !== 'create' && <> · <code>{action.member.username}</code></>}
            </DialogTitle>
            <DialogDescription className="my-3 text-sm text-ink-muted">{descriptions[action.kind]}</DialogDescription>
            <form className="space-y-3" onSubmit={submit}>
              {action.kind === 'create' && (
                <div>
                  <label className="label" htmlFor="member-username">Username</label>
                  <input className="input" id="member-username" name="username" autoComplete="off" required disabled={pending}
                    maxLength={128} pattern="[A-Za-z0-9][A-Za-z0-9_.\-]*" aria-describedby="member-name-hint" />
                  <p className="mt-1 text-xs text-ink-muted" id="member-name-hint">
                    Start with a letter or number. Use A–Z, a–z, 0–9, periods, underscores or hyphens.
                  </p>
                </div>
              )}
              {(action.kind === 'create' || action.kind === 'reset') && (
                <div>
                  <label className="label" htmlFor="member-password">New password</label>
                  <input className="input" id="member-password" name="password" type="password" autoComplete="new-password"
                    required disabled={pending} minLength={action.kind === 'reset' ? 12 : undefined} aria-describedby="member-password-hint" />
                  <p className="mt-1 text-xs text-ink-muted" id="member-password-hint">
                    {action.kind === 'reset' ? 'At least 12 characters.' : 'Use 8–1,024 bytes.'}
                  </p>
                </div>
              )}
              {error && <p className="notice notice-error" role="alert">{error}</p>}
              <div className="flex flex-wrap justify-end gap-2">
                <Button type="button" disabled={pending} onClick={() => selectAction(null)}>Cancel</Button>
                <Button type="submit" variant={action.kind === 'disable' || action.kind === 'revoke' ? 'dangerSolid' : 'primary'}
                  disabled={busy}>{pending ? 'Saving…' : labels[action.kind]}</Button>
              </div>
            </form>
          </DialogContent>
        </Dialog>
      )}
    </Panel>
  );
}
