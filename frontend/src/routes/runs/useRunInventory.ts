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

export function useRunInventory() {
  const { principal } = useAuth();
  const onRuns = useMatch('/runs');
  const refresh = useRef(-1);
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
        refresh.current++;
        return listRuns(undefined, cached?.data ? { signal: context.signal } : undefined);
      }
      // TanStack replays every loaded page on refetch. Rotate through idle
      // pages on polls, but recheck changed cursors, active runs, route entry
      // and explicit invalidations against the server.
      if (cached?.data) {
        const { pages, pageParams } = cached.data;
        const index = pageParams.indexOf(cursor);
        if (index > 0) {
          const poll = refresh.current > 0 && !cached.isInvalidated && !cached.error;
          const idle = index !== refresh.current % pages.length && !hasActiveRun(pages[index]);
          if (!onlineManager.isOnline() || (poll && idle)) return pages[index];
        }
      }
      return listRuns({ cursor }, { signal: context.signal });
    },
    getNextPageParam: page => page.next_cursor,
    select: loadedRuns,
    refetchOnMount: onRuns ? 'always' : true,
    refetchInterval: ({ state }) => onRuns || state.data?.pages.some(hasActiveRun) ? 15_000 : false,
    retry: false,
  });
  const denied = query.error instanceof ApiError && [401, 403].includes(query.error.status);
  const unavailable = query.isError && (!query.isFetchNextPageError || denied);
  return {
    runs: unavailable ? [] : query.data ?? [],
    unavailable,
    pending: query.isPending,
    hasMore: !unavailable && query.hasNextPage,
    fetching: query.isFetching,
    loadingMore: query.isFetchingNextPage,
    failedMore: query.isFetchNextPageError,
    loadMore: () => query.fetchNextPage({ cancelRefetch: false }),
  };
}
