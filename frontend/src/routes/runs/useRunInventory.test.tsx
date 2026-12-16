import { onlineManager, QueryClientProvider } from '@tanstack/react-query';
import { act, renderHook, waitFor } from '@testing-library/react';
import { MemoryRouter } from 'react-router-dom';
import { afterEach, expect, it, vi } from 'vitest';
import { fetchSessionState, type SessionState } from '../../api/authClient';
import { AuthProvider, useAuth } from '../../app/auth';
import { createTestQueryClient } from '../../test/test-utils';
import { useRunInventory } from './useRunInventory';

afterEach(() => {
  onlineManager.setOnline(true);
  vi.mocked(fetchSessionState).mockReset();
  vi.useRealTimers();
  vi.unstubAllGlobals();
});

function page(ids: string[], next_cursor: string | null, fields: { active_attempt_id?: string; revision?: number } = {}) {
  const runs = ids.map(run_id => ({ run_id, workflow_id: 'same-pack', active_attempt_id: null, revision: 1, ...fields }));
  return Response.json({ runs, next_cursor });
}

function account(user_id: string): SessionState {
  return { ok: true, setup_required: false, authenticated: true, principal: { user_id, username: user_id, role: 'member' } };
}

function open(route: string, ...pages: (Response | Promise<Response> | Error)[]) {
  const fetch = vi.fn();
  for (const response of pages) {
    if (response instanceof Error) fetch.mockRejectedValueOnce(response);
    else fetch.mockResolvedValueOnce(response);
  }
  vi.stubGlobal('fetch', fetch);
  const client = createTestQueryClient();
  // Match Providers so short reconnects do not automatically reload a fresh list.
  client.setQueryDefaults(['runs'], { staleTime: 15_000 });
  const session = (user_id: string) => client.setQueryData(['auth', 'session'], account(user_id));
  session('first');
  const { result } = renderHook(useRunInventory, {
    wrapper: ({ children }) => (
      <QueryClientProvider client={client}>
        <AuthProvider><MemoryRouter initialEntries={[route]}>{children}</MemoryRouter></AuthProvider>
      </QueryClientProvider>
    ),
  });
  return {
    result, session, client,
    ids: () => result.current.runs.map(run => run.run_id),
    urls: () => fetch.mock.calls.map(([url]) => url),
  };
}

const root = '/api/v1/runs';
const advance = (ms: number) => act(async () => { await vi.advanceTimersByTimeAsync(ms); });
const reset = 'Failed to fetch';
const failure = (fault: number | string) =>
  typeof fault === 'number' ? Response.json({}, { status: fault }) : new TypeError(fault);

it('keeps a first-page failure without data unavailable', async () => {
  const { result, ids, urls } = open('/runs', failure(503));
  await waitFor(() => expect(result.current.unavailable).toBe(true));
  expect(ids()).toEqual([]);
  expect(result.current.hasMore).toBe(false);
  expect(urls()).toEqual([root]);
});

it('hides the previous inventory if the first page disconnects during refresh', async () => {
  vi.useFakeTimers();
  const { result, ids, urls } = open('/runs', page(['a'], '37'), failure(reset));
  await advance(1);
  expect(ids()).toEqual(['a']);
  await advance(15_001);
  expect(ids()).toEqual([]);
  expect(result.current).toMatchObject({ unavailable: true, failedRefresh: false, hasMore: false });
  expect(urls()).toEqual([root, root]);
});

it('keeps the failed continuation visible during a poll and retries only the latest cursor', async () => {
  vi.useFakeTimers();
  let release!: (response: Response) => void;
  const pending = new Promise<Response>(resolve => { release = resolve; });
  const { result, ids, urls } = open('/runs',
    page(['a'], '4711'), failure(503), pending, page(['c'], null));
  await advance(1);
  await act(async () => { await result.current.loadMore(); });
  await advance(1);
  expect(result.current.failedMore).toBe(true);
  await advance(15_000);
  expect(ids()).toEqual(['a']);
  expect(result.current).toMatchObject({ fetching: true, failedMore: true, hasMore: true });
  release(page(['b'], '4912'));
  await advance(2);
  expect(ids()).toEqual(['b']);
  await act(async () => { await Promise.all([result.current.loadMore(), result.current.loadMore()]); });
  await advance(1);
  expect(ids()).toEqual(['b', 'c']);
  expect(result.current.hasMore).toBe(false);
  expect(urls()).toEqual([root, root + '?cursor=4711', root, root + '?cursor=4912']);
});

it.each([
  { next: null, faults: [503] },
  { next: '8822', faults: [503] },
  { next: '8822', faults: [reset] },
  { next: null, faults: [503, reset] },
  { next: null, faults: ['Load failed'] },
  { next: null, faults: ['NetworkError when attempting to fetch resource.'] },
])('retries a failed refresh without advancing past the loaded pages ($faults, next $next)', async ({ next, faults }) => {
  vi.useFakeTimers();
  const { result, ids, urls, client } = open('/runs',
    page(['a'], '4711'), page(['b'], next),
    ...faults.flatMap(fault => [page(['a'], '4711'), failure(fault)]),
    page(['a'], '4711'), page(['c'], null));
  await advance(1);
  await act(async () => { await result.current.loadMore(); });
  await advance(15_002);
  for (let i = 0; i < faults.length; i++) {
    expect(ids()).toEqual(['a', 'b']);
    expect(client.getQueryState(['runs', 'first'])?.status).toBe('error');
    expect(result.current).toMatchObject({ failedRefresh: true, failedMore: false, unavailable: false, hasMore: !!next });
    await act(async () => { await Promise.all([result.current.retryRefresh(), result.current.retryRefresh()]); });
    await advance(1);
  }
  expect(ids()).toEqual(['a', 'c']);
  expect(result.current).toMatchObject({ failedRefresh: false, hasMore: false });
  const pair = [root, root + '?cursor=4711'];
  expect(urls()).toEqual(Array(faults.length + 2).fill(pair).flat());
});

it.each([
  { reason: 'abort', response: new DOMException('Cancelled', 'AbortError') },
  { reason: 'untyped fetch error', response: new Error(reset) },
  { reason: 'unexpected type error', response: new TypeError('Invalid request') },
  { reason: 'invalid JSON', response: new Response('{') },
  { reason: 'malformed page', response: Response.json({ next_cursor: null }) },
  { reason: 'invalid cursor', response: failure(400) },
])('does not treat $reason as a transient refresh failure', async ({ response }) => {
  vi.useFakeTimers();
  const { result, ids } = open('/runs',
    page(['a'], '37'), page(['b'], null), page(['a'], '37'), response);
  await advance(1);
  await act(async () => { await result.current.loadMore(); });
  await advance(15_002);
  expect(ids()).toEqual([]);
  expect(result.current).toMatchObject({ unavailable: true, failedRefresh: false });
});

it.each([
  [401, 503], [403, 503], [401, reset], [403, reset],
] as const)('keeps a denied inventory hidden until revalidated (%i then %s)', async (status, fault) => {
  vi.useFakeTimers();
  const { result, ids } = open('/runs',
    page(['a'], '37'), page(['b'], null),
    page(['a'], '37'), failure(status),
    page(['a'], '37'), failure(fault),
    page(['a'], '37'), page(['c'], null));
  await advance(1);
  await act(async () => { await result.current.loadMore(); });
  await advance(15_002);
  expect(ids()).toEqual([]);
  await advance(15_000);
  expect(ids()).toEqual([]);
  expect(result.current.unavailable).toBe(true);
  await advance(15_000);
  expect(ids()).toEqual(['a', 'c']);
});

it.each([
  ['a', '82', 503], ['new', '37', 503], ['a', '82', reset], ['new', '37', reset],
] as const)('does not restore a stale list after the prefix changes to %s / %s (%s)', async (id, cursor, fault) => {
  vi.useFakeTimers();
  const { result, ids, urls } = open('/runs',
    page(['a'], '37'), page(['private'], null),
    page([id], cursor), failure(fault),
    page([id], cursor), page(['visible'], null));
  await advance(1);
  await act(async () => { await result.current.loadMore(); });
  await advance(15_002);
  expect(urls().at(-1)).toBe(root + '?cursor=' + cursor);
  expect(ids()).toEqual([]);
  expect(result.current.unavailable).toBe(true);
  await advance(15_000);
  expect(ids()).toEqual([id, 'visible']);
});

it('rechecks an idle page when the first page changes but keeps the same cursor', async () => {
  vi.useFakeTimers();
  const { result, ids, urls } = open('/runs',
    page(['a', 'b'], '4711'), page(['private'], null),
    page(['a', 'b'], '4711'), page(['private'], null),
    page(['new', 'b'], '4711'), failure(503),
    page(['new', 'b'], '4711'), page(['visible'], null));
  await advance(1);
  await act(async () => { await result.current.loadMore(); });
  await advance(15_002);
  expect(ids()).toEqual(['a', 'b', 'private']);
  await advance(15_000);
  const pair = [root, root + '?cursor=4711'];
  expect(urls()).toEqual([...pair, ...pair, ...pair]);
  expect(ids()).toEqual([]);
  expect(result.current.unavailable).toBe(true);
  await advance(15_000);
  expect(ids()).toEqual(['new', 'b', 'visible']);
});

it.each(['a', 'b'])('rechecks the former third page when its cursor now follows first-page ID %s', async id => {
  vi.useFakeTimers();
  const { result, ids, urls } = open('/runs',
    page(['a'], '4711'), page(['b'], '8822'), page(['private'], null),
    page([id], '8822'), failure(503),
    page([id], '8822'), page(['visible'], null));
  await advance(1);
  await act(async () => { await result.current.loadMore(); });
  await act(async () => { await result.current.loadMore(); });
  await advance(15_002);
  expect(urls().slice(3)).toEqual([root, root + '?cursor=8822']);
  expect(ids()).toEqual([]);
  expect(result.current.unavailable).toBe(true);
  await advance(15_000);
  expect(ids()).toEqual([id, 'visible']);
  expect(result.current.hasMore).toBe(false);
});

it('refreshes the idle tail when the middle page changes order', async () => {
  vi.useFakeTimers();
  const { result, ids, urls } = open('/runs',
    page(['a'], '7'), page(['b', 'c', 'd'], '45'), page(['old'], null),
    page(['a'], '7'), page(['c', 'b', 'd'], '45'), page(['new'], null));
  await advance(1);
  await act(async () => { await result.current.loadMore(); });
  await act(async () => { await result.current.loadMore(); });
  await advance(15_002);
  expect(ids()).toEqual(['a', 'c', 'b', 'd', 'new']);
  expect(urls().slice(3)).toEqual([root, root + '?cursor=7', root + '?cursor=45']);
});

it('does not accept an offline page as verification after access was denied', async () => {
  vi.useFakeTimers();
  let release!: (response: Response) => void;
  const pending = new Promise<Response>(resolve => { release = resolve; });
  const { result, ids, urls } = open('/runs',
    page(['a'], '37'), page(['private'], null), page(['a'], '37'), failure(403), pending);
  await advance(1);
  await act(async () => { await result.current.loadMore(); });
  await advance(30_002);
  expect(result.current.unavailable).toBe(true);
  onlineManager.setOnline(false);
  release(page(['a'], '37'));
  await advance(2);
  expect(ids()).toEqual([]);
  expect(urls()).toEqual([root, root + '?cursor=37', root, root + '?cursor=37', root]);
});

it('reads a single page once per interval and stops polling outside Runs when an attempt ends', async () => {
  vi.useFakeTimers();
  const { result, ids, urls } = open('/workflows', page(['a'], null, { active_attempt_id: 'active' }), page(['a'], null));
  await advance(14_999);
  expect(ids()).toEqual(['a']);
  expect(result.current.hasMore).toBe(false);
  expect(urls()).toEqual([root]);
  await advance(30_000);
  expect(result.current.runs[0].active_attempt_id).toBeNull();
  expect(urls()).toEqual([root, root]);
});

it('polls only requested pages and follows the new cursor chain when visibility changes', async () => {
  vi.useFakeTimers();
  const { result, ids, urls } = open('/runs',
    page(['a', 'b'], '18'),
    page(['a', 'b'], '18'),
    page(['c', 'd'], '902'),
    page(['b', 'c'], '87'), page(['d', 'e'], '1204'),
    page(['f'], null),
    page(['f'], null),
  );
  await advance(15_001);
  expect(ids()).toEqual(['a', 'b']);
  expect(urls()).toEqual([root, root]);
  await act(async () => { await result.current.loadMore(); });
  await advance(1);
  expect(ids()).toEqual(['a', 'b', 'c', 'd']);
  await advance(15_000);
  expect(ids()).toEqual(['b', 'c', 'd', 'e']);
  expect(urls()).toEqual([root, root, root + '?cursor=18', root, root + '?cursor=87']);
  await act(async () => { await result.current.loadMore(); });
  await advance(1);
  expect(ids()).toEqual(['b', 'c', 'd', 'e', 'f']);
  expect(result.current.hasMore).toBe(false);
  expect(urls().at(-1)).toBe(root + '?cursor=1204');
  await advance(15_000);
  expect(ids()).toEqual(['f']);
  expect(urls().slice(6)).toEqual([root]);
});

it('does not download the whole history every tick after reaching the last page', async () => {
  vi.useFakeTimers();
  const { result, ids, urls } = open('/runs',
    page(['a'], '7'), page(['b'], '45'), page(['c'], null),
    page(['a'], '7'), page(['b'], '45', { revision: 2 }),
    page(['a'], '7'), page(['c'], null, { revision: 3 }),
    page(['a'], '7'),
  );
  await advance(1);
  for (let i = 0; i < 2; i++) {
    await act(async () => { await result.current.loadMore(); });
    await advance(1);
  }
  expect(result.current.hasMore).toBe(false);
  await advance(45_000);
  expect(ids()).toEqual(['a', 'b', 'c']);
  expect(result.current.runs.map(run => run.revision)).toEqual([1, 2, 3]);
  expect(urls().slice(3)).toEqual([root, root + '?cursor=7', root, root + '?cursor=45', root]);
});

function reconnect() {
  onlineManager.setOnline(false);
  onlineManager.setOnline(true);
}

function holdSession() {
  let resolve!: (session: SessionState) => void;
  vi.mocked(fetchSessionState).mockReturnValueOnce(new Promise(done => { resolve = done; }));
  return resolve;
}

function holdPage() {
  let release!: (response: Response) => void;
  const response = new Promise<Response>(resolve => { release = resolve; });
  return { response, release };
}

// Flush the session notification and then the inventory it enables.
async function settleInventory() {
  await advance(1);
  await advance(1);
}

it.each(['offline', 'reconnected'])('keeps the workspace waiting when the initial answer arrives %s', async phase => {
  vi.useFakeTimers();
  const initial = holdSession();
  const current = holdSession();
  const client = createTestQueryClient();
  // RequireAuth has no inventory observer until the first session succeeds.
  const { result } = renderHook(useAuth, {
    wrapper: ({ children }) => (
      <QueryClientProvider client={client}><AuthProvider>{children}</AuthProvider></QueryClientProvider>
    ),
  });
  onlineManager.setOnline(false);
  if (phase === 'offline') initial(account('first'));
  await advance(5_000);
  expect(result.current).toMatchObject({ loading: true, principal: null });
  expect(fetchSessionState).toHaveBeenCalledTimes(1);

  onlineManager.setOnline(true);
  if (phase === 'reconnected') initial(account('first'));
  await advance(1_000);
  expect(result.current).toMatchObject({ loading: true, principal: null });
  current(account('second'));
  await advance(2);
  expect(result.current).toMatchObject({ loading: false, principal: { user_id: 'second' } });
  expect(fetchSessionState).toHaveBeenCalledTimes(2);
});

it.each(['two pages', 'retry'])('keeps %s hidden when a same-account check is interrupted', async history => {
  vi.useFakeTimers();
  const retry = history === 'retry';
  const { result, client, ids, urls } = open('/runs', page(['a'], '211'),
    retry ? failure(503) : page(['tail'], null), page(['a'], '211'), page(['tail'], null));
  await advance(1);
  await act(async () => { await result.current.loadMore(); });
  await advance(1);
  const interrupted = holdSession();
  const current = holdSession();
  onlineManager.setOnline(false);
  await advance(1);
  expect(ids()).toEqual(retry ? ['a'] : ['a', 'tail']);
  expect(result.current.failedMore).toBe(retry);
  onlineManager.setOnline(true);
  await advance(2);
  const pair = [root, root + '?cursor=211'];
  function expectWaiting() {
    expect(result.current).toMatchObject({ pending: true, runs: [], hasMore: false });
    expect(urls()).toEqual(pair);
  }
  expectWaiting();
  // Even synchronous readers must never see a rollback to idle between checks.
  const statuses: string[] = [];
  const unsubscribe = client.getQueryCache().subscribe(({ type, query }) => {
    if (type === 'updated' && query.queryKey[0] === 'auth') statuses.push(query.state.fetchStatus);
  });
  onlineManager.setOnline(false);
  await advance(150);
  expectWaiting();
  interrupted(account('first'));
  await advance(150);
  expectWaiting();
  expect(statuses.at(-1)).toBe('paused');
  expect(fetchSessionState).toHaveBeenCalledTimes(1);
  onlineManager.setOnline(true);
  await advance(2);
  expectWaiting();
  unsubscribe();
  expect(statuses).not.toContain('idle');
  current(account('first'));
  await settleInventory();
  if (retry) {
    expect(ids()).toEqual(['a']);
    expect(result.current.hasMore).toBe(true);
    await act(async () => { await result.current.loadMore(); });
    await advance(1);
  }
  expect(ids()).toEqual(['a', 'tail']);
  expect(urls()).toEqual(retry ? [...pair, ...pair] : pair);
  expect(fetchSessionState).toHaveBeenCalledTimes(2);
});

const pollReads = [root, root + '?cursor=211', root];

async function holdFirstPageOfPoll(...following: Response[]) {
  vi.useFakeTimers();
  const poll = holdPage();
  const inventory = open('/runs', page(['a'], '211'), page(['a2'], null), poll.response, ...following);
  await advance(1);
  await act(async () => { await inventory.result.current.loadMore(); });
  await advance(15_001);
  expect(inventory.urls()).toEqual(pollReads);
  return { ...inventory, release: poll.release };
}

it.each([
  { cursor: '218', phase: 'offline' },
  { cursor: '211', phase: 'offline' },
  { cursor: '218', phase: 'verifying' },
])('stops a poll between pages when the first page returns cursor $cursor while $phase', async ({ cursor, phase }) => {
  const { result, ids, urls, release } = await holdFirstPageOfPoll(page(['early-b', 'late-b'], null));
  const confirm = holdSession();
  onlineManager.setOnline(false);
  if (phase === 'verifying') onlineManager.setOnline(true);
  release(page(['a'], cursor));
  await advance(2);
  expect(urls()).toEqual(pollReads);
  if (phase === 'offline') {
    expect(ids()).toEqual(cursor === '211' ? ['a', 'a2'] : []);
    expect(result.current.unavailable).toBe(cursor !== '211');
    onlineManager.setOnline(true);
    await advance(2);
  }
  expect(result.current).toMatchObject({ runs: [], pending: true, hasMore: false });
  confirm(account('second'));
  await settleInventory();
  expect(ids()).toEqual(['early-b', 'late-b']);
  expect(urls()).toEqual([...pollReads, root]);
  expect(fetchSessionState).toHaveBeenCalledTimes(1);
});

it('keeps a changed prefix hidden through a second disconnect until the same account refreshes', async () => {
  const { result, ids, urls, release } = await holdFirstPageOfPoll(page(['new'], '220'), page(['tail'], null));
  const interrupted = holdSession();
  reconnect();
  release(page(['a'], '218'));
  await advance(2);
  onlineManager.setOnline(false);
  interrupted(account('first'));
  await advance(2);
  expect(result.current).toMatchObject({ runs: [], unavailable: true, hasMore: false });
  const confirm = holdSession();
  onlineManager.setOnline(true);
  await advance(2);
  expect(ids()).toEqual([]);
  expect(urls()).toEqual(pollReads);
  confirm(account('first'));
  await settleInventory();
  expect(ids()).toEqual(['new', 'tail']);
  expect(urls()).toEqual([...pollReads, root, root + '?cursor=220']);
  expect(fetchSessionState).toHaveBeenCalledTimes(2);
});

it('waits for the current session when the inventory first mounts offline', async () => {
  vi.useFakeTimers();
  onlineManager.setOnline(false);
  const { result, ids, urls } = open('/runs', page(['early-b', 'late-b'], null));
  await advance(5_000);
  expect(urls()).toEqual([]);
  const confirm = holdSession();
  onlineManager.setOnline(true);
  await advance(1_000);
  expect(result.current).toMatchObject({ runs: [], pending: true, hasMore: false });
  expect(urls()).toEqual([]);
  confirm(account('second'));
  await settleInventory();
  expect(ids()).toEqual(['early-b', 'late-b']);
  expect(urls()).toEqual([root]);
  expect(fetchSessionState).toHaveBeenCalledTimes(1);
});

it('ignores a late first page from an earlier visit to the same account', async () => {
  vi.useFakeTimers();
  const first = holdPage();
  const { result, ids, urls, session } = open('/runs', first.response, page(['b'], '211'), page(['now'], null));
  await advance(1);
  session('second');
  await settleInventory();
  expect(ids()).toEqual(['b']);
  vi.mocked(fetchSessionState).mockResolvedValueOnce(account('first'));
  reconnect();
  await settleInventory();
  expect(ids()).toEqual(['now']);
  first.release(page(['old'], '210'));
  await advance(2);
  expect(ids()).toEqual(['now']);
  expect(result.current.hasMore).toBe(false);
  expect(urls()).toEqual([root, root, root]);
  expect(fetchSessionState).toHaveBeenCalledTimes(1);
});

it.each([
  { history: 'a fresh cursor', prior: [], idsBefore: ['old'], retry: false },
  { history: 'a failed continuation', prior: [failure(503)], idsBefore: ['old'], retry: true },
  { history: 'two loaded pages', prior: [page(['old-tail'], null)], idsBefore: ['old', 'old-tail'], retry: false },
])('starts over on a short account round trip after $history', async ({ prior, idsBefore, retry }) => {
  vi.useFakeTimers();
  const current = holdPage();
  const { result, ids, urls } = open('/runs',
    page(['old'], '210'), ...prior, page(['other'], '211'), current.response, page(['new-tail'], null));
  await advance(1);
  if (prior.length) {
    await act(async () => { await result.current.loadMore(); });
    await advance(1);
  }
  expect(result.current.failedMore).toBe(retry);
  expect(ids()).toEqual(idsBefore);

  vi.mocked(fetchSessionState).mockResolvedValueOnce(account('second')).mockResolvedValueOnce(account('first'));
  reconnect();
  await settleInventory();
  expect(ids()).toEqual(['other']);
  reconnect();
  await advance(2);
  expect(result.current).toMatchObject({ runs: [], pending: true, hasMore: false, failedMore: false, failedRefresh: false });
  const reads = [root, ...prior.map(() => root + '?cursor=210'), root, root];
  expect(urls()).toEqual(reads);

  current.release(page(['new'], '218'));
  await advance(2);
  expect(ids()).toEqual(['new']);
  expect(urls()).toEqual(reads);
  await act(async () => { await result.current.loadMore(); });
  await advance(1);
  expect(ids()).toEqual(['new', 'new-tail']);
  expect(urls()).toEqual([...reads, root + '?cursor=218']);
  expect(fetchSessionState).toHaveBeenCalledTimes(2);
});

it('starts at the new account’s first page on a reconnect before either query goes stale', async () => {
  vi.useFakeTimers();
  const { result, ids, urls } = open('/runs', page(['a'], '211'), page(['early-b', 'late-b'], null));
  await advance(5_000);
  expect(result.current.hasMore).toBe(true);
  onlineManager.setOnline(false);
  vi.mocked(fetchSessionState).mockResolvedValueOnce(account('second'));
  await advance(5_000);
  onlineManager.setOnline(true);
  await advance(500);
  await advance(500);
  expect(fetchSessionState).toHaveBeenCalledTimes(1);
  expect(ids()).toEqual(['early-b', 'late-b']);
  expect(result.current.hasMore).toBe(false);
  expect(urls()).toEqual([root, root]);
});

it('shares one reconnect check with another reader before resuming a queued continuation', async () => {
  vi.useFakeTimers();
  const { result, ids, urls, client } = open('/runs', page(['a'], '211'), page(['b'], null));
  await advance(1);
  const confirm = holdSession();
  onlineManager.setOnline(false);
  const queued = result.current.loadMore();
  onlineManager.setOnline(true);
  const shared = client.refetchQueries({ queryKey: ['auth', 'session'] }, { cancelRefetch: false });
  await advance(1);
  expect(result.current.pending).toBe(true);
  expect(urls()).toEqual([root]);
  confirm(account('second'));
  await act(async () => { await Promise.all([shared, queued]); });
  await advance(1);
  await advance(1);
  expect(fetchSessionState).toHaveBeenCalledTimes(1);
  expect(ids()).toEqual(['b']);
  expect(urls()).toEqual([root, root]);
});

it.each(['first', 'second'])('uses only the latest overlapping session check (%s)', async user => {
  vi.useFakeTimers();
  const { result, ids, urls, client } = open('/runs', page(['a'], '211'), page(['next'], null));
  await advance(1);
  const release = holdSession();
  const confirm = holdSession();
  reconnect();
  const queued = result.current.loadMore();
  await advance(1);
  reconnect();
  await advance(1);
  expect(fetchSessionState).toHaveBeenCalledTimes(2);
  expect(result.current.hasMore).toBe(false);
  expect(ids()).toEqual([]);
  expect(urls()).toEqual([root]);
  confirm(account(user));
  await advance(2);
  release(account(user === 'first' ? 'second' : 'first'));
  await queued;
  await advance(2);
  expect(client.getQueryData(['auth', 'session'])).toEqual(account(user));
  if (user === 'first') {
    expect(ids()).toEqual(['a']);
    expect(result.current.fetching).toBe(false);
    await act(async () => { await result.current.loadMore(); });
    await advance(1);
    expect(ids()).toEqual(['a', 'next']);
    expect(urls()).toEqual([root, root + '?cursor=211']);
  } else {
    expect(ids()).toEqual(['next']);
    expect(urls()).toEqual([root, root]);
  }
});

it.each(['error', 'denied', 'signed out'])('blocks continuation and poll after a failed session check (%s)', async reason => {
  vi.useFakeTimers();
  const { result, ids, urls, client } = open('/runs', page(['a'], '211'), failure(503));
  await advance(1);
  await act(async () => { await result.current.loadMore(); });
  await advance(1);
  expect(result.current.failedMore).toBe(true);
  const retry = result.current.loadMore;
  if (reason === 'error') vi.mocked(fetchSessionState).mockRejectedValueOnce(failure(reset));
  else vi.mocked(fetchSessionState).mockResolvedValueOnce({
    ...account('first'), ok: reason !== 'denied', authenticated: reason !== 'signed out',
  });
  reconnect();
  await advance(2);
  if (reason === 'error') expect(client.getQueryData(['auth', 'session'])).toEqual(account('first'));
  expect(ids()).toEqual([]);
  expect(result.current.hasMore).toBe(false);
  await act(async () => { await retry(); });
  await advance(15_002);
  expect(urls()).toEqual([root, root + '?cursor=211']);
  expect(fetchSessionState).toHaveBeenCalledTimes(1);
});

it('shares one reconnect check across a same-account refresh, retry and subsequent pages', async () => {
  vi.useFakeTimers();
  const { result, ids, urls } = open('/runs',
    page(['old'], '211'), failure(503), page(['a'], '214'), failure(503), page(['b'], '220'), page(['c'], null));
  await advance(1);
  await act(async () => { await result.current.loadMore(); });
  await advance(1);
  vi.mocked(fetchSessionState).mockResolvedValueOnce(account('first'));
  reconnect();
  await advance(2);
  expect(ids()).toEqual(['a']);
  await act(async () => { await result.current.loadMore(); });
  await advance(1);
  expect(result.current.failedMore).toBe(true);
  for (let i = 0; i < 2; i++) {
    await act(async () => { await result.current.loadMore(); });
    await advance(1);
  }
  expect(ids()).toEqual(['a', 'b', 'c']);
  expect(urls()).toEqual([root, root + '?cursor=211', root, root + '?cursor=214', root + '?cursor=214', root + '?cursor=220']);
  expect(fetchSessionState).toHaveBeenCalledTimes(1);
});

it('isolates the next account even if the previous account’s continuation finishes late', async () => {
  let finish!: (response: Response) => void;
  const delayed = new Promise<Response>(resolve => { finish = resolve; });
  const { result, session, ids, urls } = open('/runs', page(['a'], '19'), delayed, page(['b'], null));
  await waitFor(() => expect(ids()).toEqual(['a']));
  const continuation = result.current.loadMore();
  await waitFor(() => expect(result.current.loadingMore).toBe(true));
  const signal = vi.mocked(fetch).mock.calls.at(-1)?.[1]?.signal;
  act(() => { session('second'); });
  await waitFor(() => expect(ids()).toEqual(['b']));
  expect(signal?.aborted).toBe(true);
  await act(async () => {
    finish(page(['private'], null));
    await continuation;
  });
  expect(ids()).toEqual(['b']);
  expect(urls()).toEqual([root, root + '?cursor=19', root]);
});

it.each(['offline', 'reconnecting'])('does not replay an old cursor while %s mid-poll', async phase => {
  vi.useFakeTimers();
  let release!: (response: Response) => void;
  const pending = new Promise<Response>(resolve => { release = resolve; });
  const { result, ids, urls, client, session } = open('/runs',
    page(['a'], '951'), page(['a2'], null), pending, page(['b'], null));
  await advance(1);
  await act(async () => { await result.current.loadMore(); });
  await advance(15_001);
  expect(urls()).toEqual([root, root + '?cursor=951', root]);

  let confirm!: (value: ReturnType<typeof account>) => void;
  if (phase === 'offline') onlineManager.setOnline(false);
  else void client.fetchQuery({
    queryKey: ['auth', 'session'],
    queryFn: () => new Promise(resolve => { confirm = resolve; }),
  });
  release(page(['a'], '951'));
  await advance(1);
  expect(urls()).toHaveLength(3);
  if (phase === 'offline') {
    expect(ids()).toEqual(['a', 'a2']);
    session('second');
    vi.mocked(fetchSessionState).mockResolvedValueOnce(account('second'));
    onlineManager.setOnline(true);
  } else confirm(account('second'));
  await advance(1);
  expect(urls()).toEqual([root, root + '?cursor=951', root, root]);
  await advance(1);
  expect(ids()).toEqual(['b']);
});

it.each([401, 403])('hides previously loaded runs when access is denied (%i)', async status => {
  const { result, ids } = open('/runs', page(['a'], '37'), Response.json({}, { status }));
  await waitFor(() => expect(ids()).toEqual(['a']));
  await act(async () => { await result.current.loadMore(); });
  await waitFor(() => expect(result.current.unavailable).toBe(true));
  expect(ids()).toEqual([]);
  expect(result.current.hasMore).toBe(false);
});
