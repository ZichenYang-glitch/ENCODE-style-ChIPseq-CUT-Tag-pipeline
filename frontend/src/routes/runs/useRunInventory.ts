import {
  CancelledError, onlineManager, useInfiniteQuery, useQuery, useQueryClient, type InfiniteData,
} from '@tanstack/react-query';
import { useEffect, useRef } from 'react';
import { useMatch } from 'react-router-dom';
import { fetchSessionState, type SessionState } from '../../api/authClient';
import { ApiError } from '../../api/fetcher';
import type { RunListResponse } from '../../api/generated/models';
import { listRuns } from '../../api/generated/runs/runs';

const sessionKey = ['auth', 'session'] as const;

function sessionUserId(data: SessionState | undefined) {
  return data?.ok && data.authenticated && !data.setup_required ? data.principal?.user_id : undefined;
}

function loadedRuns({ pages }: InfiniteData<RunListResponse>) {
  const runs = pages.flatMap(page => page.runs);
  return [...new Map(runs.map(run => [run.run_id, run])).values()];
}

function hasActiveRun(page: RunListResponse) {
  return page.runs.some(run => run.active_attempt_id);
}

function sameVisibility(previous: RunListResponse | undefined, page: RunListResponse) {
  return previous !== undefined && previous.next_cursor === page.next_cursor &&
    previous.runs.length === page.runs.length &&
    previous.runs.every((run, i) => run.run_id === page.runs[i].run_id);
}

function isTransientRefreshError(error: unknown) {
  if (error instanceof ApiError) return error.status >= 500;
  // Fetch rejects with TypeError on a reset before headers arrive. Restrict
  // this to browser network errors so unrelated TypeErrors still hide stale rows.
  return error instanceof TypeError && [
    'Failed to fetch',
    'NetworkError when attempting to fetch resource.',
    'Load failed',
  ].includes(error.message);
}

// A poll replaces TanStack's fetch direction while the previous error is still visible.
class RetryablePageError extends Error {
  constructor(readonly action: 'more' | 'refresh', readonly cause: unknown) {
    super('Run page request failed');
  }
}

export function useRunInventory() {
  const client = useQueryClient();
  // Share AuthProvider's query without a second fetch on mount or focus.
  const session = useQuery({ queryKey: sessionKey, queryFn: fetchSessionState, enabled: false, retry: false });
  const { refetch: verifySession } = session;
  const userId = sessionUserId(session.data);
  useEffect(() => onlineManager.subscribe(online => {
    // Only checks started on this connection can be shared. Retire the old
    // request on disconnect, before any reader starts the next one.
    if (online) void verifySession({ cancelRefetch: false });
    else void client.cancelQueries({ queryKey: sessionKey, exact: true, fetchStatus: 'fetching' });
  }), [client, verifySession]);

  useEffect(() => () => {
    // Keep pages across route changes. On an account switch, a quick return
    // must start at page one even if this query would still be fresh.
    if (userId && sessionUserId(client.getQueryData(sessionKey)) !== userId) {
      client.removeQueries({ queryKey: ['runs', userId], exact: true });
    }
  }, [client, userId]);

  const onRuns = useMatch('/runs');
  const refresh = useRef({ tick: -1, unchanged: true });
  const query = useInfiniteQuery({
    queryKey: ['runs', userId],
    enabled: !!userId && session.isSuccess,
    initialPageParam: undefined as string | undefined,
    queryFn: async context => {
      const { pageParam: cursor, queryKey } = context;
      const cached = client.getQueryState<InfiniteData<RunListResponse>>(queryKey);
      const index = cached?.data?.pageParams.indexOf(cursor) ?? -1;
      const more = cached?.fetchMeta?.fetchMore?.direction === 'forward';
      // A poll can reach a new cursor or revisit an old one after earlier
      // IDs changed. Only reuse a known page behind an unchanged prefix.
      const replay = cursor !== undefined && !more;
      const reusable = replay && index > 0 && refresh.current.unchanged;

      // A poll or a queued click can cross a reconnect between two pages.
      const check = client.getQueryCache().find<SessionState>({ queryKey: sessionKey });
      if (check?.state.fetchStatus === 'fetching') {
        const { signal } = context;
        try {
          await check.promise;
        } catch (error) {
          // Stop the waiting fetch without rolling back to a superseded page chain.
          if (error instanceof CancelledError && !signal.aborted) {
            void client.cancelQueries({ queryKey, exact: true }, { revert: !replay || reusable });
          }
          throw error;
        }
        signal.throwIfAborted();
      }
      // A failed recheck can leave the previous principal in data.
      const state = check?.state;
      if (state?.status !== 'success' || state.fetchStatus !== 'idle' || state.isInvalidated ||
        !queryKey[1] || sessionUserId(state.data) !== queryKey[1]) {
        throw new Error('Account not verified');
      }

      if (!onlineManager.isOnline()) {
        if (!cached?.data || !reusable) throw new Error('Run visibility changed while offline');
        if (cached.error) throw cached.error;
        return cached.data.pages[index];
      }
      if (cursor === undefined) {
        refresh.current = { tick: cached?.data ? refresh.current.tick + 1 : 0, unchanged: true };
      }
      if (!cached?.data) return listRuns();

      const cycle = refresh.current;
      const { pages } = cached.data;
      if (reusable) {
        const poll = cycle.tick > 0 && !cached.isInvalidated && !cached.error;
        const idle = index !== cycle.tick % pages.length && !hasActiveRun(pages[index]);
        if (poll && idle) return pages[index];
      }
      try {
        const page = await listRuns(cursor === undefined ? undefined : { cursor }, { signal: context.signal });
        if (!more && !sameVisibility(pages[index], page)) cycle.unchanged = false;
        return page;
      } catch (error) {
        // Never revive a denied or superseded snapshot until a whole refresh succeeds.
        const canKeep = !cached.error || cached.error instanceof RetryablePageError;
        if (cursor === undefined || !canKeep || context.signal.aborted) throw error;
        if (error instanceof ApiError && [401, 403].includes(error.status)) throw error;
        if (more) throw new RetryablePageError('more', error);
        if (reusable && isTransientRefreshError(error)) {
          throw new RetryablePageError('refresh', error);
        }
        throw error;
      }
    },
    getNextPageParam: page => page.next_cursor,
    select: loadedRuns,
    refetchOnMount: onRuns ? 'always' : true,
    refetchInterval: ({ state }) => onRuns || state.data?.pages.some(hasActiveRun) ? 15_000 : false,
    retry: false,
  });
  const checking = session.fetchStatus !== 'idle';
  const failed = query.error instanceof RetryablePageError ? query.error.action : null;
  const unavailable = !userId || session.isError || (query.isError && !failed);
  return {
    runs: checking || unavailable ? [] : query.data ?? [],
    unavailable,
    pending: checking || (!unavailable && query.isPending),
    hasMore: !checking && !unavailable && query.hasNextPage,
    fetching: query.isFetching,
    loadingMore: query.isFetchingNextPage,
    failedMore: failed === 'more',
    failedRefresh: failed === 'refresh',
    loadMore: () => query.fetchNextPage({ cancelRefetch: false }),
    retryRefresh: () => query.refetch({ cancelRefetch: false }),
  };
}
