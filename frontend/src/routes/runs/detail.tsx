import { useQuery } from '@tanstack/react-query';
import { Link, useParams, useSearchParams } from 'react-router-dom';
import { getRun } from '../../api/generated/runs/runs';
import { EvidenceWorkbench } from '../../features/evidence/EvidenceWorkbench';
import { HandoffWorkbench } from '../../features/handoff/HandoffWorkbench';

export function RunDetailPage() {
  const { runId = '' } = useParams();
  const [search, setSearch] = useSearchParams();
  const view = search.get('view') === 'handoff' ? 'handoff' : 'evidence';
  const query = useQuery({ queryKey: ['run', runId], queryFn: () => getRun(runId), enabled: Boolean(runId) });
  if (query.isPending) {
    return (
      <div role="status" className="panel space-y-2.5 p-4">
        <div className="skeleton-bar w-64" />
        <div className="skeleton-bar h-24 w-full" />
        <p className="m-0 text-xs text-ink-muted">Loading Run identity…</p>
      </div>
    );
  }
  if (query.isError) return <p role="alert" className="notice notice-error">Run unavailable. No state was inferred from cached tasks.</p>;
  return (
    <div className="space-y-3">
      <section className="panel flex flex-wrap items-center justify-between gap-2 px-3.5 py-2.5">
        <div className="min-w-0">
          <h2 className="panel-title flex flex-wrap items-center gap-2">
            <span>Run</span>
            <code className="metric-chip">{query.data.run.run_id}</code>
          </h2>
          <p className="m-0 mt-0.5 text-xs text-ink-muted">{query.data.run.workflow_id} · three planes: Run / Attempt / Generation</p>
        </div>
        <nav className="flex rounded-md border border-border-strong bg-surface-inset p-0.5" aria-label="Run views">
          <Link
            className={view === 'evidence' ? 'button-primary !min-h-7 !px-3 !text-xs' : 'button-secondary !min-h-7 !border-transparent !bg-transparent !px-3 !text-xs !text-ink-muted hover:!text-ink'}
            aria-current={view === 'evidence' ? 'page' : undefined}
            to={`/runs/${encodeURIComponent(runId)}?view=evidence`}
            onClick={() => setSearch({ view: 'evidence' })}
          >
            Evidence
          </Link>
          <Link
            className={view === 'handoff' ? 'button-primary !min-h-7 !px-3 !text-xs' : 'button-secondary !min-h-7 !border-transparent !bg-transparent !px-3 !text-xs !text-ink-muted hover:!text-ink'}
            aria-current={view === 'handoff' ? 'page' : undefined}
            to={`/runs/${encodeURIComponent(runId)}?view=handoff`}
            onClick={() => setSearch({ view: 'handoff' })}
          >
            Bundle &amp; Tracks
          </Link>
        </nav>
      </section>
      {view === 'evidence' ? (
        <EvidenceWorkbench key={`${runId}-evidence`} initialRun={query.data.run} />
      ) : (
        <HandoffWorkbench key={`${runId}-handoff`} run={query.data.run} />
      )}
    </div>
  );
}
