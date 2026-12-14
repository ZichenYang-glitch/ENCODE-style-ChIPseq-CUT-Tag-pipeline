import { useInfiniteQuery } from '@tanstack/react-query';
import { useState } from 'react';
import { ApiError, fetcher } from '../../api/fetcher';
import type { ReferenceProfilesResponse, WorkflowListItem } from '../../api/generated/models';
import { getListCompatibleReferenceProfilesUrl, listCompatibleReferenceProfiles } from '../../api/generated/workflows/workflows';
import { StatusPill } from '../../components/scientific/StatusPill';
import { Button } from '../../components/ui/button';

// The generated operation models the first page. Go also returns a continuation cursor.
type ReferencePage = ReferenceProfilesResponse & { next_cursor?: string | null; complete?: boolean };

function isPublicLabel(value: unknown) {
  return typeof value === 'string' && value.trim() !== '' && !/[\\/]/.test(value);
}

async function loadPage(workflowId: string, cursor: string | undefined, signal: AbortSignal) {
  const id = encodeURIComponent(workflowId);
  const page: ReferencePage = cursor === undefined
    ? await listCompatibleReferenceProfiles(id, { signal })
    : await fetcher<ReferencePage>(`${getListCompatibleReferenceProfilesUrl(id)}?cursor=${encodeURIComponent(cursor)}`,
      { method: 'GET', signal });
  const validProfiles = Array.isArray(page.profiles) && page.profiles.every(profile =>
    isPublicLabel(profile.name) && isPublicLabel(profile.reference_profile_revision_id) && typeof profile.ready === 'boolean'
  );
  const next = page.next_cursor;
  const validCursor = next == null ? page.complete !== false : typeof next === 'string' && next.trim() !== '';
  if (!validProfiles || !validCursor) throw new Error('Invalid reference page');
  return page;
}

function ReferenceList({ workflow }: { workflow: WorkflowListItem }) {
  const query = useInfiniteQuery({
    queryKey: ['compatible-references', workflow.workflow_id, workflow.version],
    initialPageParam: undefined as string | undefined,
    queryFn: ({ pageParam, signal }) => loadPage(workflow.workflow_id, pageParam, signal),
    getNextPageParam: page => page.complete ? undefined : page.next_cursor,
    staleTime: 0,
    gcTime: 0,
    retry: false,
  });
  if (query.isPending || query.isRefetching) return <p role="status">Loading compatible references…</p>;

  const profiles = query.data?.pages.flatMap(page => page.profiles) ?? [];
  const next = query.data?.pages.at(-1)?.next_cursor;
  const repeatedRevision = new Set(profiles.map(profile => profile.reference_profile_revision_id)).size !== profiles.length;
  const retryNext = query.isFetchNextPageError && (!(query.error instanceof ApiError) || query.error.status >= 500);
  if ((query.isError && !retryNext) || (next && query.data?.pageParams.includes(next)) || repeatedRevision) {
    return (
      <div className="mt-2 flex flex-wrap items-center gap-2">
        <span role="alert" className="text-status-failed">Could not load compatible references.</span>
        <Button size="sm" onClick={() => void query.refetch()}>Retry</Button>
      </div>
    );
  }
  if (!profiles.length && !query.hasNextPage) return <p role="status">No compatible references for this workflow.</p>;
  return (
    <div className="mt-2 space-y-2">
      <ul tabIndex={0} aria-label={`Compatible references for ${workflow.workflow_id}`}
        className="max-h-64 divide-y divide-border-hairline overflow-y-auto border-y border-border-hairline">
        {profiles.map(({ name, reference_profile_revision_id: revision, ready }) => (
          <li key={revision} className="flex flex-wrap items-baseline gap-x-3 gap-y-1 py-2">
            <div className="min-w-0 flex-[1_1_11rem] [overflow-wrap:anywhere]">
              <div className="font-medium text-ink">{name}</div>
              <div className="text-xs text-ink-muted">Revision <code>{revision}</code></div>
            </div>
            <StatusPill status={ready ? 'READY' : 'FAILED'} label={ready ? 'Available' : 'Unavailable'} />
          </li>
        ))}
      </ul>
      <div className="flex flex-wrap items-center justify-between gap-2">
        <span role="status" className="text-xs text-ink-muted">
          {profiles.length} loaded · {profiles.filter(profile => profile.ready).length} available
        </span>
        {retryNext && <span role="alert" className="text-status-failed">Could not load more references.</span>}
        {query.hasNextPage && (
          <Button size="sm" disabled={query.isFetchingNextPage} onClick={() => void query.fetchNextPage()}>
            {query.isFetchingNextPage ? 'Loading…' : retryNext ? 'Retry' : 'Load more'}
          </Button>
        )}
      </div>
    </div>
  );
}

export function CompatibleReferences({ workflow }: { workflow: WorkflowListItem }) {
  const [open, setOpen] = useState(false);
  return (
    <details className="text-[13px]" onToggle={event => setOpen(event.currentTarget.open)}>
      <summary className="min-h-6 font-medium text-ink">Compatible references</summary>
      {open && <ReferenceList workflow={workflow} />}
    </details>
  );
}
