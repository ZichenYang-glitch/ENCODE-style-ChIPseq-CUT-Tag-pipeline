import { onlineManager, useInfiniteQuery, type InfiniteData } from '@tanstack/react-query';
import { useRef } from 'react';
import { useMatch } from 'react-router-dom';
import type { SessionState } from '../../api/authClient';
import { ApiError } from '../../api/fetcher';
import type { RunListResponse } from '../../api/generated/models';
import { listRuns } from '../../api/generated/runs/runs';
import { useAuth } from '../../app/auth';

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
  const { principal } = useAuth();
  const onRuns = useMatch('/runs');
  const refresh = useRef({ tick: -1, unchanged: true });
  const query = useInfiniteQuery({
    queryKey: ['runs', principal?.user_id],
    initialPageParam: undefined as string | undefined,
    queryFn: async context => {
      const { pageParam: cursor, client, queryKey } = context;
      // Reconnect can refresh the session mid-poll. Wait for that check
      // before sending a previous account's cursor with the new cookie.
      const session = client.getQueryCache().find<SessionState>({ queryKey: ['auth', 'session'] });
      if (session?.state.fetchStatus === 'fetching') await session.promise;
      if (session?.state.data?.principal?.user_id !== queryKey[1]) throw new Error('Account changed');

      const cached = client.getQueryState<InfiniteData<RunListResponse>>(queryKey);
      if (cursor === undefined) {
        refresh.current = { tick: refresh.current.tick + 1, unchanged: true };
      }
      if (!cached?.data) return listRuns();

      const cycle = refresh.current;
      const { pages, pageParams } = cached.data;
      const index = pageParams.indexOf(cursor);
      const more = cached.fetchMeta?.fetchMore?.direction === 'forward';
      // TanStack replays every loaded page on refetch. A cursor can recur
      // after earlier IDs or cursors change, so rotate idle pages only
      // while the entire prefix still matches.
      if (index > 0) {
        if (!onlineManager.isOnline()) {
          if (!cycle.unchanged) throw new Error('Run visibility changed while offline');
          if (cached.error) throw cached.error;
          return pages[index];
        }
        const poll = cycle.tick > 0 && !cached.isInvalidated && !cached.error;
        const idle = index !== cycle.tick % pages.length && !hasActiveRun(pages[index]);
        if (poll && idle && cycle.unchanged) return pages[index];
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
        if (cycle.unchanged && index > 0 && isTransientRefreshError(error)) {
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
  const failed = query.error instanceof RetryablePageError ? query.error.action : null;
  const unavailable = query.isError && !failed;
  return {
    runs: unavailable ? [] : query.data ?? [],
    unavailable,
    pending: query.isPending,
    hasMore: !unavailable && query.hasNextPage,
    fetching: query.isFetching,
    loadingMore: query.isFetchingNextPage,
    failedMore: failed === 'more',
    failedRefresh: failed === 'refresh',
    loadMore: () => query.fetchNextPage({ cancelRefetch: false }),
    retryRefresh: () => query.refetch({ cancelRefetch: false }),
  };
}
