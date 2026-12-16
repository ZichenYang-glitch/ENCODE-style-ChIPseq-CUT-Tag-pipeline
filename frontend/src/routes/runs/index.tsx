import { useLayoutEffect, useRef } from 'react';
import { Link, useOutletContext } from 'react-router-dom';
import type { RunRecord } from '../../api/generated/models';
import { runStateToStatus, StatusPill } from '../../components/scientific/StatusPill';
import { Button } from '../../components/ui/button';
import type { useRunInventory } from './useRunInventory';

type ExtendedRun = RunRecord & { last_attempt_id?: string | null };

export function RunsPage() {
  const inventory = useOutletContext<ReturnType<typeof useRunInventory>>();
  const { runs, hasMore, loadingMore, failedMore, failedRefresh } = inventory;
  const retry = failedMore || failedRefresh;
  const list = useRef<HTMLUListElement>(null);
  const nextRow = useRef<number>();
  useLayoutEffect(() => {
    if (loadingMore || nextRow.current === undefined) return;
    const row = list.current?.children[nextRow.current];
    nextRow.current = undefined;
    if (row instanceof HTMLElement) {
      row.focus({ preventScroll: true });
      row.scrollIntoView({ block: 'center' });
    }
  }, [loadingMore, runs]);

  if (inventory.pending) {
    return (
      <div role="status" className="panel space-y-2.5 p-4">
        <div className="skeleton-bar w-48" />
        <div className="skeleton-bar h-28 w-full" />
        <p className="m-0 text-xs text-ink-muted">Loading run inventory…</p>
      </div>
    );
  }
  if (inventory.unavailable) return <p role="alert" className="notice notice-error">Run inventory unavailable.</p>;
  return (
    <section className="space-y-6">
      <header className="sticky top-[var(--bar-height)] z-10 flex flex-wrap items-center justify-between gap-2 bg-surface py-2">
        <h1>Runs</h1>
        <div className="flex flex-wrap items-center gap-3">
          <span role="status" className="text-xs text-ink-muted">
            {runs.length} {runs.length === 1 ? 'run' : 'runs'}{hasMore && ' loaded'}
          </span>
          {retry && (
            <span role="alert" className="text-sm text-status-failed">
              {failedRefresh ? 'Could not refresh runs. Showing previously loaded runs.' : 'Could not load more runs.'}
            </span>
          )}
          {(hasMore || failedRefresh) && (
            <Button type="button" size="sm" disabled={inventory.fetching} onClick={failedRefresh ? inventory.retryRefresh : () => {
              nextRow.current = runs.length;
              void inventory.loadMore();
            }}>
              {loadingMore ? 'Loading…' : retry ? 'Retry' : 'Load more runs'}
            </Button>
          )}
        </div>
      </header>
      <ul ref={list} className="divide-y divide-border-hairline border-y border-border-hairline">
        {runs.map((run: ExtendedRun) => {
          const path = `/runs/${encodeURIComponent(run.run_id)}`;
          const attempt = run.active_attempt_id ?? run.last_attempt_id;
          return (
            <li key={run.run_id} tabIndex={-1} className="flex flex-wrap items-center gap-4 py-5 text-sm">
              <div className="min-w-0 flex-[1_1_18rem] space-y-1">
                <div className="flex flex-wrap items-center gap-2.5">
                  <h2 className="font-semibold">{run.workflow_id}</h2>
                  <StatusPill status={runStateToStatus(run.state)} label={run.state} />
                </div>
                <p className="text-xs text-ink-muted">Run <code>{run.run_id}</code> · Rev {run.revision}</p>
              </div>
              <div className="min-w-0 flex-[1_1_16rem] space-y-1 text-xs text-ink-muted">
                <p>Updated <time dateTime={run.updated_at}>{run.updated_at}</time></p>
                {attempt && <p>{run.active_attempt_id ? 'Active' : 'Last'} attempt <code>{attempt}</code></p>}
              </div>
              <div className="flex items-center gap-4">
                <Link className="font-medium hover:underline" to={path + '?view=evidence'}>Run details</Link>
                <Link className="rounded-lg bg-surface-inset px-3 py-2 font-medium hover:bg-surface-hover" to={path + '?view=handoff'}>Results</Link>
              </div>
            </li>
          );
        })}
      </ul>
      {runs.length === 0 && !hasMore && (
        <div className="empty-state m-4">
          <p className="m-0 font-medium text-ink">No runs yet.</p>
          <p className="m-0 text-xs">Launch a validated snapshot from a ready Pack in <Link className="text-accent underline" to="/workflows">Packs</Link>.</p>
        </div>
      )}
    </section>
  );
}
