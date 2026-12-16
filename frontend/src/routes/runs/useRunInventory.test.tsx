import { onlineManager, QueryClientProvider } from '@tanstack/react-query';
import { act, renderHook, waitFor } from '@testing-library/react';
import { MemoryRouter } from 'react-router-dom';
import { afterEach, expect, it, vi } from 'vitest';
import { AuthProvider } from '../../app/auth';
import { createTestQueryClient } from '../../test/test-utils';
import { useRunInventory } from './useRunInventory';

afterEach(() => {
  onlineManager.setOnline(true);
  vi.useRealTimers();
  vi.unstubAllGlobals();
});

function page(ids: string[], next_cursor: string | null, fields: { active_attempt_id?: string; revision?: number } = {}) {
  const runs = ids.map(run_id => ({ run_id, workflow_id: 'same-pack', active_attempt_id: null, revision: 1, ...fields }));
  return Response.json({ runs, next_cursor });
}

function account(user_id: string) {
  return { authenticated: true, principal: { user_id, username: user_id, role: 'member' } };
}

function open(route: string, ...pages: (Response | Promise<Response>)[]) {
  const fetch = vi.fn();
  for (const response of pages) fetch.mockResolvedValueOnce(response);
  vi.stubGlobal('fetch', fetch);
  const client = createTestQueryClient();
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
const failure = (status: number) => Response.json({}, { status });

it('keeps a first-page failure without data unavailable', async () => {
  const { result, ids, urls } = open('/runs', failure(503));
  await waitFor(() => expect(result.current.unavailable).toBe(true));
  expect(ids()).toEqual([]);
  expect(result.current.hasMore).toBe(false);
  expect(urls()).toEqual([root]);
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

it.each([null, '8822'])('retries a failed refresh without advancing past the loaded pages (next %s)', async next => {
  vi.useFakeTimers();
  const { result, ids, urls, client } = open('/runs',
    page(['a'], '4711'), page(['b'], next),
    page(['a'], '4711'), failure(503),
    page(['a'], '4711'), page(['c'], null));
  await advance(1);
  await act(async () => { await result.current.loadMore(); });
  await advance(15_002);
  expect(ids()).toEqual(['a', 'b']);
  expect(client.getQueryState(['runs', 'first'])?.status).toBe('error');
  expect(result.current).toMatchObject({ failedRefresh: true, failedMore: false, hasMore: !!next });
  await act(async () => { await Promise.all([result.current.retryRefresh(), result.current.retryRefresh()]); });
  await advance(1);
  expect(ids()).toEqual(['a', 'c']);
  expect(result.current).toMatchObject({ failedRefresh: false, hasMore: false });
  const pair = [root, root + '?cursor=4711'];
  expect(urls()).toEqual([...pair, ...pair, ...pair]);
});

it.each([401, 403])('keeps a denied inventory hidden through a later 503 until revalidated (%i)', async status => {
  vi.useFakeTimers();
  const { result, ids } = open('/runs',
    page(['a'], '37'), page(['b'], null),
    page(['a'], '37'), failure(status),
    page(['a'], '37'), failure(503),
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

it.each([['a', '82'], ['new', '37']])('does not restore a stale list after the prefix changes to %s / %s', async (id, cursor) => {
  vi.useFakeTimers();
  const { result, ids, urls } = open('/runs',
    page(['a'], '37'), page(['private'], null),
    page([id], cursor), failure(503),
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

it('isolates the next account even if the previous account’s continuation finishes late', async () => {
  let finish!: (response: Response) => void;
  const delayed = new Promise<Response>(resolve => { finish = resolve; });
  const { result, session, ids, urls } = open('/runs', page(['a'], '19'), delayed, page(['b'], null));
  await waitFor(() => expect(ids()).toEqual(['a']));
  const continuation = result.current.loadMore();
  await waitFor(() => expect(result.current.loadingMore).toBe(true));
  act(() => { session('second'); });
  await waitFor(() => expect(ids()).toEqual(['b']));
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
    session('second');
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
