import { useQuery } from '@tanstack/react-query';
import type { WorkspaceInventory } from './index';
import { Link, useOutletContext, useParams, useSearchParams } from 'react-router-dom';
import { ApiError } from '../../api/fetcher';
import { getRun } from '../../api/generated/runs/runs';
import { EvidenceWorkbench } from '../../features/evidence/EvidenceWorkbench';
import { HandoffWorkbench } from '../../features/handoff/HandoffWorkbench';

export function RunDetailPage() {
  const inventory = useOutletContext<WorkspaceInventory | null>();
  const { runId = '' } = useParams();
  const [search] = useSearchParams();
  const view = search.get('view') === 'handoff' ? 'handoff' : 'evidence';
  const query = useQuery({
    queryKey: ['run', runId],
    queryFn: ({ signal }) => getRun(runId, { signal }),
    enabled: Boolean(runId),
  });
  if (query.isPending) {
    return (
      <div role="status" className="panel space-y-2.5 p-4">
        <div className="skeleton-bar w-64" />
        <div className="skeleton-bar h-24 w-full" />
        <p className="m-0 text-xs text-ink-muted">Loading run…</p>
      </div>
    );
  }
  if (query.error instanceof ApiError && [401, 403].includes(query.error.status)) {
    return <p role="alert" className="notice notice-error">You don’t have access to this run.</p>;
  }
  if (query.isError || query.data.run.run_id !== runId) {
    return <p role="alert" className="notice notice-error">This run is unavailable.</p>;
  }

  const { run } = query.data;
  const base = `/runs/${encodeURIComponent(runId)}`;
  return (
    <div className="min-w-0 space-y-5">
      <header className="flex flex-wrap items-center justify-between gap-3">
        <div>
          <h1>{inventory?.workflows.find(item => item.workflow_id === run.workflow_id)?.name || run.workflow_id}</h1>
          <details className="mt-1 text-xs text-ink-muted">
            <summary className="w-fit">Run information</summary>
            <p className="mt-2">Run <code>{runId}</code> · Revision {run.revision}</p>
            <p>Workflow <code>{run.workflow_id}</code></p>
            <p>Updated <time dateTime={run.updated_at}>{run.updated_at}</time></p>
          </details>
        </div>
        <nav className="step-tabs" aria-label="Run views">
          <Link aria-current={view === 'evidence' ? 'page' : undefined} to={`${base}?view=evidence`}>Run details</Link>
          <Link aria-current={view === 'handoff' ? 'page' : undefined} to={`${base}?view=handoff`}>Results</Link>
        </nav>
      </header>
      {view === 'evidence'
        ? <EvidenceWorkbench key={runId} initialRun={run} />
        : <HandoffWorkbench key={runId} run={run} />}
    </div>
  );
}
