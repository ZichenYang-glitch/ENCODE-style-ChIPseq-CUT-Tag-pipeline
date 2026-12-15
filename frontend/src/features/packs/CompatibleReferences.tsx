import { useInfiniteQuery } from '@tanstack/react-query';
import { Check, Copy } from 'lucide-react';
import { useRef, useState } from 'react';
import { ApiError } from '../../api/fetcher';
import type { WorkflowListItem } from '../../api/generated/models';
import { listCompatibleReferenceProfiles } from '../../api/generated/workflows/workflows';
import { StatusPill } from '../../components/scientific/StatusPill';
import { Button } from '../../components/ui/button';

function isPublicLabel(value: unknown) {
  return typeof value === 'string' && value.trim() !== '' && !/[\\/]/.test(value);
}

async function loadPage(workflowId: string, cursor: string | undefined, signal: AbortSignal) {
  const page = await listCompatibleReferenceProfiles(encodeURIComponent(workflowId), { cursor }, { signal });
  const validProfiles = Array.isArray(page.profiles) && page.profiles.every(profile =>
    isPublicLabel(profile.name) && isPublicLabel(profile.reference_profile_revision_id) && typeof profile.ready === 'boolean'
  );
  const next = page.next_cursor;
  const validCursor = next == null ? page.complete !== false : typeof next === 'string' && next.trim() !== '';
  if (!validProfiles || !validCursor) throw new Error('Invalid reference page');
  return page;
}

export type ReferenceSource = Pick<WorkflowListItem, 'workflow_id' | 'version'>;

export function ReferenceList({ workflow, onChoose, preview }: {
  workflow: ReferenceSource;
  onChoose?: (revision: string) => void;
  preview?: boolean;
}) {
  const input = useRef<HTMLInputElement>(null);
  const [filter, setFilter] = useState('');
  const [copy, setCopy] = useState<{ revision: string; state: 'pending' | 'copied' | 'manual' } | null>(null);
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
        <Button type="button" size="sm" onClick={() => void query.refetch()}>Retry</Button>
      </div>
    );
  }
  if (!profiles.length && !query.hasNextPage) return (
    <p role="status">{preview ? 'No reference revisions are listed in this preview.' : 'No compatible references for this workflow.'}</p>
  );

  const term = filter.trim().toLowerCase();
  const matches = term ? profiles.filter(profile =>
    profile.name.toLowerCase().includes(term) || profile.reference_profile_revision_id.toLowerCase().includes(term)
  ) : profiles;

  function changeFilter(value: string) {
    setFilter(value);
    setCopy(null);
  }

  async function copyRevision(revision: string) {
    // A later copy or filter change supersedes a pending clipboard request.
    const attempt = { revision, state: 'pending' } as const;
    setCopy(attempt);
    try {
      await navigator.clipboard.writeText(revision);
      setCopy(current => current === attempt ? { revision, state: 'copied' } : current);
    } catch {
      setCopy(current => current === attempt ? { revision, state: 'manual' } : current);
    }
  }

  return (
    <div className="mt-2 space-y-2">
      <div className="flex items-end gap-2">
        <label className="min-w-0 flex-1">
          <span className="label">Filter loaded references</span>
          <input ref={input} type="search" className="input" placeholder="Name or revision" autoComplete="off"
            value={filter} onChange={event => changeFilter(event.target.value)} />
        </label>
        {filter && (
          <Button type="button" variant="ghost" onClick={() => { changeFilter(''); input.current?.focus(); }}>
            Clear filter
          </Button>
        )}
      </div>
      {matches.length > 0 ? (
        <ul tabIndex={0} aria-label={`Compatible references for ${workflow.workflow_id}`}
          className="max-h-64 divide-y divide-border-hairline overflow-y-auto border-y border-border-hairline">
          {matches.map(({ name, reference_profile_revision_id: revision, ready }) => (
            <li key={revision} className="flex flex-wrap items-center gap-x-3 gap-y-1 py-2">
              <div className="min-w-0 flex-[1_1_11rem] [overflow-wrap:anywhere]">
                <div className="font-medium text-ink">{name}</div>
                <div className="text-xs text-ink-muted">Revision <code>{revision}</code></div>
              </div>
              <div className="flex flex-wrap items-center gap-2">
                <StatusPill status={ready ? 'READY' : 'FAILED'} label={ready ? 'Available' : 'Unavailable'} />
                {ready && (onChoose ? (
                  <Button type="button" size="sm" aria-label={`Use revision ${revision}`}
                    onClick={() => onChoose(revision)}>
                    Use
                  </Button>
                ) : (
                  <Button type="button" size="sm" variant="ghost" aria-label={`Copy revision ${revision}`}
                    onClick={() => void copyRevision(revision)}>
                    {copy?.revision === revision && copy.state === 'copied'
                      ? <Check aria-hidden size={13} className="text-status-published" />
                      : <Copy aria-hidden size={13} />}
                    Copy
                  </Button>
                ))}
              </div>
              {ready && copy?.revision === revision && (
                <div role="status" className="min-w-0 basis-full text-xs text-ink-muted">
                  {copy.state === 'copied' && 'Revision copied.'}
                  {copy.state === 'manual' && <>
                    Clipboard unavailable. Copy the revision manually.
                    <input aria-label="Revision to copy" className="input mt-1 font-mono" value={revision}
                      readOnly autoFocus onFocus={event => event.currentTarget.select()} />
                  </>}
                </div>
              )}
            </li>
          ))}
        </ul>
      ) : term && (
        <p role="status">
          No matches in loaded references. {retryNext ? 'Retry or clear the filter.' :
            query.hasNextPage ? 'Load more or clear the filter.' : 'Clear the filter.'}
        </p>
      )}
      <div className="flex flex-wrap items-center justify-between gap-2">
        <span role="status" className="text-xs text-ink-muted">
          {term && `Showing ${matches.length} of `}{profiles.length} loaded · {matches.filter(profile => profile.ready).length} available
        </span>
        {retryNext && <span role="alert" className="text-status-failed">Could not load more references.</span>}
        {query.hasNextPage && (
          <Button type="button" size="sm" disabled={query.isFetchingNextPage} onClick={event => {
            // The last page removes this button. Keep keyboard users in the list controls.
            if (event.detail === 0) input.current?.focus();
            void query.fetchNextPage();
          }}>
            {query.isFetchingNextPage ? 'Loading…' : retryNext ? 'Retry' : 'Load more'}
          </Button>
        )}
      </div>
    </div>
  );
}

export function CompatibleReferences({ workflow, preview }: { workflow: WorkflowListItem; preview?: boolean }) {
  const [open, setOpen] = useState(false);
  return (
    <details className="text-[13px]" onToggle={event => setOpen(event.currentTarget.open)}>
      <summary className="min-h-6 font-medium text-ink">Compatible references</summary>
      {open && <ReferenceList key={JSON.stringify([workflow.workflow_id, workflow.version])} workflow={workflow} preview={preview} />}
    </details>
  );
}
