import { useQuery } from '@tanstack/react-query';
import { Link } from 'react-router-dom';
import { listRuns } from '../../api/generated/runs/runs';
import type { RunRecord } from '../../api/generated/models';
import { runStateToStatus, StatusPill } from '../../components/scientific/StatusPill';

type ExtendedRun = RunRecord & { last_attempt_id?: string | null; current_generation_id?: string | null };

export function RunsPage() {
  const query = useQuery({ queryKey: ['runs'], queryFn: () => listRuns(), refetchInterval: 15_000 });
  if (query.isPending) {
    return (
      <div role="status" className="panel space-y-2.5 p-4">
        <div className="skeleton-bar w-48" />
        <div className="skeleton-bar h-28 w-full" />
        <p className="m-0 text-xs text-ink-muted">Loading run inventory…</p>
      </div>
    );
  }
  if (query.isError) return <p role="alert" className="notice notice-error">Run inventory unavailable.</p>;
  return (
    <section className="panel overflow-hidden">
      <header className="panel-header">
        <div>
          <h2 className="panel-title">Run Inventory</h2>
          <p className="m-0 text-xs text-ink-muted">Run, Attempt and Generation remain separate identities.</p>
        </div>
        <span className="metric-chip">{query.data.runs.length} run(s)</span>
      </header>
      <div className="overflow-x-auto">
        <table className="data-table min-w-[56rem]">
          <thead>
            <tr>
              <th>Run</th>
              <th>Pack</th>
              <th>State</th>
              <th className="text-right">Rev</th>
              <th>Active / Last Attempt</th>
              <th>Updated</th>
              <th>Evidence</th>
              <th>Handoff</th>
            </tr>
          </thead>
          <tbody>
            {query.data.runs.map((rawRun) => {
              const run = rawRun as ExtendedRun;
              const attempt = run.active_attempt_id ?? run.last_attempt_id ?? null;
              return (
                <tr key={run.run_id}>
                  <td><code className="metric-chip">{run.run_id}</code></td>
                  <td className="font-mono text-xs">{run.workflow_id}</td>
                  <td><StatusPill status={runStateToStatus(run.state)} label={run.state} /></td>
                  <td className="metric text-right">{run.revision}</td>
                  <td className="metric">
                    {attempt ? (
                      <span className="inline-flex items-center gap-1.5">
                        <span>{attempt}</span>
                        <span className="text-[10px] text-ink-muted">{run.active_attempt_id ? 'active' : 'last'}</span>
                      </span>
                    ) : '—'}
                  </td>
                  <td className="metric text-ink-muted">{run.updated_at}</td>
                  <td><Link className="font-medium text-accent underline underline-offset-2 hover:text-accent-hover" to={`/runs/${encodeURIComponent(run.run_id)}?view=evidence`}>Open</Link></td>
                  <td><Link className="font-medium text-accent underline underline-offset-2 hover:text-accent-hover" to={`/runs/${encodeURIComponent(run.run_id)}?view=handoff`}>Bundle</Link></td>
                </tr>
              );
            })}
          </tbody>
        </table>
      </div>
      {query.data.runs.length === 0 && (
        <div className="empty-state m-4">
          <p className="m-0 font-medium text-ink">No runs yet.</p>
          <p className="m-0 text-xs">Launch a validated snapshot from a ready Pack in <Link className="text-accent underline" to="/workflows">Packs</Link>.</p>
        </div>
      )}
    </section>
  );
}
