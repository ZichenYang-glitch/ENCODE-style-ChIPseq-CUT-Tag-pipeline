import { useQuery } from '@tanstack/react-query';
import { Link } from 'react-router-dom';
import { listRuns } from '../../api/generated/runs/runs';
import { StatusPill, type ScientificStatus } from '../../components/scientific/StatusPill';

function runStatus(state: string): ScientificStatus {
  if (state === 'succeeded') return 'SUCCEEDED';
  if (state === 'failed') return 'FAILED';
  if (state === 'running') return 'RUNNING';
  if (state === 'publishing') return 'PUBLISHING';
  if (state === 'reconciling') return 'RECONCILING';
  if (state === 'cancelled') return 'CANCELLED';
  return 'PENDING';
}

export function RunsPage() {
  const query = useQuery({ queryKey: ['runs'], queryFn: () => listRuns(), refetchInterval: 15_000 });
  if (query.isPending) return <p role="status">Loading run inventory…</p>;
  if (query.isError) return <p role="alert" className="notice notice-error">Run inventory unavailable.</p>;
  return (
    <section className="panel overflow-x-auto">
      <header className="panel-header"><div><h2 className="panel-title">Run Inventory</h2><p className="m-0 text-xs text-ink-muted">Run, Attempt and Generation remain separate identities.</p></div></header>
      <table className="data-table min-w-[52rem]"><thead><tr><th>Run</th><th>Pack</th><th>State</th><th>Revision</th><th>Active Attempt</th><th>Updated</th><th>Evidence</th><th>Handoff</th></tr></thead><tbody>
        {query.data.runs.map((run) => <tr key={run.run_id}><td><code className="metric">{run.run_id}</code></td><td>{run.workflow_id}</td><td><StatusPill status={runStatus(run.state)} label={run.state} /></td><td className="metric">{run.revision}</td><td className="metric">{run.active_attempt_id ?? '—'}</td><td className="metric">{run.updated_at}</td><td><Link className="text-accent underline" to={`/runs/${encodeURIComponent(run.run_id)}?view=evidence`}>Open</Link></td><td><Link className="text-accent underline" to={`/runs/${encodeURIComponent(run.run_id)}?view=handoff`}>Bundle</Link></td></tr>)}
      </tbody></table>
      {query.data.runs.length === 0 && <p className="p-6 text-center text-ink-muted">No runs yet. Launch from a ready Pack.</p>}
    </section>
  );
}
