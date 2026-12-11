import { useQuery } from '@tanstack/react-query';
import { Link, useParams } from 'react-router-dom';
import { getWorkflow } from '../../api/generated/workflows/workflows';
import { Button } from '../../components/ui/button';
import { Panel, PanelHeader } from '../../components/ui/panel';
import { EnvironmentStrip } from '../../features/packs/EnvironmentStrip';

export function PackDetailPage() {
  const { workflowId = '' } = useParams();
  const query = useQuery({ queryKey: ['workflow', workflowId], queryFn: () => getWorkflow(workflowId), enabled: Boolean(workflowId) });
  if (query.isPending) return <p role="status">Loading Pack metadata…</p>;
  if (query.isError || !query.data) return <p role="alert" className="notice notice-error">Pack metadata unavailable.</p>;
  const { workflow, environment } = query.data;
  return (
    <div className="mx-auto max-w-6xl space-y-3">
      <EnvironmentStrip environment={environment} />
      <Panel>
        <PanelHeader
          title={workflow.name}
          actions={workflow.ready ? (
            <Button asChild variant="primary"><Link to={`/workflows/${encodeURIComponent(workflow.workflow_id)}/new-run`}>Author New Run</Link></Button>
          ) : (
            <Button variant="primary" disabled title={workflow.readiness_reasons?.join(' · ') || 'Pack readiness checks failed'}>Author New Run</Button>
          )}
        >
          <p className="m-0 font-mono text-xs text-ink-muted">{workflow.workflow_id} · {workflow.version}</p>
        </PanelHeader>
        <div className="grid gap-4 p-4 md:grid-cols-[minmax(0,1fr)_18rem]">
          <div><h3 className="mt-0 text-sm">Scientific contract</h3><p className="text-sm text-ink-muted">{query.data.description || 'Pack-declared inputs, validation hooks, execution and Run Bundle outputs.'}</p><p className="notice">Draft 2020-12 is the only browser schema dialect. Validation requires an explicit <code>shadow</code> or <code>issue_snapshot</code> mode; no run starts from this metadata page.</p></div>
          <dl className="m-0 space-y-2 text-xs"><div><dt className="text-ink-muted">Upstream</dt><dd>{workflow.upstream}</dd></div><div><dt className="text-ink-muted">Engine</dt><dd className="metric">{workflow.engine}</dd></div><div><dt className="text-ink-muted">Qualified hooks</dt><dd className="metric">{workflow.hooks.join(', ')}</dd></div><div><dt className="text-ink-muted">Tier</dt><dd>Tier {workflow.tier}</dd></div></dl>
        </div>
      </Panel>
      <Panel><PanelHeader title="Existing runs" /><p className="p-4 text-sm text-ink-muted">Inspect attempts and immutable results in <Link className="text-accent underline" to="/runs">Run Inventory</Link>.</p></Panel>
    </div>
  );
}
