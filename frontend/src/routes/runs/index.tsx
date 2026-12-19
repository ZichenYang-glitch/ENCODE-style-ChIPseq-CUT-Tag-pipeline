import { useLayoutEffect, useRef, useState } from 'react';
import { Activity, ArrowRight, ChevronRight, Plus, Search } from 'lucide-react';
import { Link, useOutletContext, useSearchParams } from 'react-router-dom';
import type { WorkflowListItem } from '../../api/generated/models';
import { runStatus, RunStatusPill } from '../../components/scientific/StatusPill';
import { Button } from '../../components/ui/button';
import { packEntry } from '../../features/packs/PackStatus';
import { WorkflowLink } from '../packs/WorkflowLink';
import type { useRunInventory } from './useRunInventory';

export type WorkspaceInventory = ReturnType<typeof useRunInventory> & {
  workflows: WorkflowListItem[];
  catalogPending: boolean;
  catalogError: boolean;
};

function FirstRun({ workflows, catalogPending, catalogError }: WorkspaceInventory) {
  const ready = workflows.filter(pack => packEntry(pack).canRun);
  return (
    <section className="mx-auto max-w-xl space-y-6 pt-6 sm:pt-12">
      <header>
        <h1>Start your first run</h1>
        <p className="mt-2 text-ink-muted">Choose a workflow to review inputs and set up your samples.</p>
      </header>
      {catalogPending ? <p role="status">Loading workflows…</p>
        : catalogError ? <p role="alert" className="notice notice-error">Workflows unavailable.</p>
        : ready.length ? (
          <div className="divide-y divide-border-hairline border-y border-border-hairline [&>a]:rounded-none">
            {ready.slice(0, 4).map(pack => <WorkflowLink key={pack.workflow_id} workflow={pack} />)}
          </div>
        ) : <p className="notice">No workflows are ready. Check availability in Workflows or contact your site administrator.</p>}
      <Link className="inline-flex items-center gap-2 font-medium text-focus-ring hover:underline" to="/workflows">
        Browse workflows <ArrowRight size={15} aria-hidden />
      </Link>
    </section>
  );
}

const date = new Intl.DateTimeFormat('en', { month: 'short', day: 'numeric', year: 'numeric', hour: '2-digit', minute: '2-digit', hourCycle: 'h23' });

export function RunsPage() {
  const inventory = useOutletContext<WorkspaceInventory>();
  const [params] = useSearchParams();
  const workflow = params.get('workflow');
  const { runs, hasMore, loadingMore, failedMore, failedRefresh, workflows } = inventory;
  const [search, setSearch] = useState('');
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

  if (inventory.pending) return <p role="status" className="text-ink-muted">Loading runs…</p>;
  if (inventory.unavailable) return <p role="alert" className="notice notice-error">Run inventory unavailable.</p>;
  if (!runs.length && !hasMore && !retry) return <FirstRun {...inventory} />;

  const names = new Map(workflows.map(pack => [pack.workflow_id, pack.name]));
  const seen = new Set<string>();
  const repeated = new Set<string>();
  for (const name of names.values()) {
    if (seen.has(name)) repeated.add(name);
    seen.add(name);
  }
  const term = search.trim().toLowerCase();
  const filtered = workflow ? runs.filter(run => run.workflow_id === workflow) : runs;
  const matches = term ? filtered.filter(run =>
    [run.workflow_id, run.run_id, names.get(run.workflow_id), runStatus(run).label]
      .some(value => value?.toLowerCase().includes(term))) : filtered;
  return (
    <section className="space-y-5">
      <header className="flex flex-wrap items-center gap-3">
        <h1 className="mr-auto">Runs</h1>
        <label className="relative max-sm:order-last max-sm:w-full">
          <Search className="pointer-events-none absolute top-2.5 left-3 text-ink-muted" size={15} aria-hidden />
          <input type="search" className="input pl-9" aria-label="Find a run" placeholder={hasMore ? 'Find a loaded run' : 'Find a run'}
            value={search} onChange={event => setSearch(event.target.value)} />
        </label>
        <Button asChild variant="primary"><Link to="/workflows"><Plus size={16} aria-hidden />New run</Link></Button>
      </header>
      <div className="flex flex-wrap items-center gap-3 text-xs text-ink-muted">
        {workflow && <Link to="/runs" className="text-focus-ring hover:underline">{workflow} · Clear filter</Link>}
        <span role="status">{(term || workflow) && matches.length + ' of '}{runs.length} {runs.length === 1 ? 'run' : 'runs'}{hasMore && ' loaded'}</span>
        {retry && <span role="alert" className="text-status-failed">
          {failedRefresh ? 'Could not refresh runs. Showing previously loaded runs.' : 'Could not load more runs.'}
        </span>}
        {(hasMore || failedRefresh) && (
          <Button type="button" size="sm" disabled={inventory.fetching} onClick={failedRefresh ? inventory.retryRefresh : () => {
            nextRow.current = matches.length;
            void inventory.loadMore();
          }}>
            {loadingMore ? 'Loading…' : retry ? 'Retry' : 'Load more runs'}
          </Button>
        )}
      </div>
      <div>
        <div className="run-row hidden pb-3 text-[13px] text-ink-muted @2xl:grid" aria-hidden>
          <span>Workflow</span><span>Updated</span><span>Status</span>
        </div>
        <ul ref={list} className="divide-y divide-border-hairline border-y border-border-hairline">
          {matches.map(run => {
            const name = names.get(run.workflow_id) || run.workflow_id;
            const updated = Date.parse(run.updated_at);
            const published = run.state === 'succeeded';
            return (
              <li key={run.run_id} tabIndex={-1}>
                <Link className="run-row grid py-4 hover:bg-surface-inset"
                  to={`/runs/${encodeURIComponent(run.run_id)}?view=${published ? 'handoff' : 'evidence'}`}>
                  <div className="flex min-w-0 items-center gap-3">
                    <Activity size={21} aria-hidden strokeWidth={1.6} className="shrink-0 text-status-running" />
                    <div className="min-w-0">
                      <h2 className="text-[15px] font-semibold">{name}</h2>
                      {repeated.has(name) && <p className="text-xs text-ink-muted">{run.workflow_id}</p>}
                      <span className="block truncate text-left text-xs text-ink-muted" dir="rtl" title={run.run_id}><bdi>{run.run_id}</bdi></span>
                    </div>
                  </div>
                  <time dateTime={run.updated_at} title={run.updated_at} className="text-[13px] text-ink-muted @max-2xl:pl-[33px]">
                    {Number.isFinite(updated) ? date.format(updated) : run.updated_at}
                  </time>
                  <span className="flex flex-col items-start gap-1 @max-2xl:pl-[33px]"><RunStatusPill run={run} /></span>
                  <ChevronRight aria-hidden size={16} className="text-ink-muted @max-2xl:col-start-2 @max-2xl:row-span-3 @max-2xl:row-start-1" />
                  <span className="sr-only">{published ? 'Results' : 'Run details'}</span>
                </Link>
              </li>
            );
          })}
        </ul>
        {!matches.length && <p className="empty-state">No matching {hasMore && 'loaded '}runs.</p>}
      </div>
    </section>
  );
}
