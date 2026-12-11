import { useQuery } from '@tanstack/react-query';
import { Link, useParams } from 'react-router-dom';
import { getWorkflow } from '../../api/generated/workflows/workflows';
import { Button } from '../../components/ui/button';
import { Panel, PanelHeader } from '../../components/ui/panel';
import { StatusPill } from '../../components/scientific/StatusPill';
import { EnvironmentStrip } from '../../features/packs/EnvironmentStrip';

export function PackDetailPage() {
  const { workflowId = '' } = useParams();
  const query = useQuery({ queryKey: ['workflow', workflowId], queryFn: () => getWorkflow(workflowId), enabled: Boolean(workflowId) });
  if (query.isPending) {
    return (
      <div role="status" className="mx-auto max-w-6xl space-y-3">
        <div className="panel p-4"><div className="skeleton-bar w-64" /></div>
        <div className="panel space-y-2 p-4"><div className="skeleton-bar w-48" /><div className="skeleton-bar h-24 w-full" /></div>
        <p className="m-0 text-xs text-ink-muted">Loading Pack metadata…</p>
      </div>
    );
  }
  if (query.isError || !query.data) return <p role="alert" className="notice notice-error">Pack metadata unavailable.</p>;
  const { workflow, environment } = query.data;
  return (
    <div className="mx-auto max-w-6xl space-y-3">
      <EnvironmentStrip environment={environment} />
      <Panel>
        <PanelHeader
          title={workflow.name}
          actions={
            workflow.ready ? (
              <Button asChild variant="primary">
                <Link to={`/workflows/${encodeURIComponent(workflow.workflow_id)}/new-run`}>Author New Run</Link>
              </Button>
            ) : (
              <Button variant="primary" disabled title={workflow.readiness_reasons?.join(' · ') || 'Pack readiness checks failed'}>
                Author New Run
              </Button>
            )
          }
        >
          <p className="m-0 mt-0.5 flex flex-wrap items-center gap-2 font-mono text-xs text-ink-muted">
            <code className="metric-chip">{workflow.workflow_id}</code>
            <span>v{workflow.version}</span>
            <StatusPill status={workflow.ready ? 'READY' : 'FAILED'} label={workflow.ready ? 'Ready' : 'Blocked'} />
          </p>
        </PanelHeader>
        <div className="grid gap-4 p-4 md:grid-cols-[minmax(0,1fr)_18rem]">
          <div className="space-y-3">
            <h3 className="m-0 text-xs font-semibold uppercase tracking-wider text-ink-muted">Scientific contract</h3>
            <p className="m-0 text-sm text-ink-muted">
              {query.data.description || 'Pack-declared inputs, validation hooks, execution and Run Bundle outputs.'}
            </p>
            <p className="notice m-0">
              Draft 2020-12 is the only browser schema dialect. Validation requires an explicit <code className="metric-chip">shadow</code> or{' '}
              <code className="metric-chip">issue_snapshot</code> mode; no run starts from this metadata page.
            </p>
          </div>
          <dl className="m-0 space-y-2 rounded-md border border-border-hairline bg-surface-inset/35 p-3 text-xs">
            <div><dt className="text-ink-muted">Upstream</dt><dd className="mt-0.5 font-medium text-ink">{workflow.upstream}</dd></div>
            <div><dt className="text-ink-muted">Engine</dt><dd className="mt-0.5 metric text-ink">{workflow.engine}</dd></div>
            <div><dt className="text-ink-muted">Qualified hooks</dt><dd className="mt-0.5 metric text-ink">{workflow.hooks.join(', ')}</dd></div>
            <div><dt className="text-ink-muted">Tier</dt><dd className="mt-0.5 font-medium text-ink">Tier {workflow.tier}</dd></div>
          </dl>
        </div>
      </Panel>
      <Panel>
        <PanelHeader title="Existing runs" />
        <p className="p-4 text-sm text-ink-muted">
          Inspect attempts and immutable results in <Link className="font-medium text-accent underline underline-offset-2" to="/runs">Run Inventory</Link>.
        </p>
      </Panel>
    </div>
  );
}
