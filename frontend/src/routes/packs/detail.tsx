import { useQuery } from '@tanstack/react-query';
import { useState } from 'react';
import { Link, useParams } from 'react-router-dom';
import type { WorkflowListItem } from '../../api/generated/models';
import { getWorkflow, getWorkflowSchema } from '../../api/generated/workflows/workflows';
import { Button } from '../../components/ui/button';
import { Panel, PanelHeader } from '../../components/ui/panel';
import { CompatibleReferences } from '../../features/packs/CompatibleReferences';
import { isReadOnlyPack, PackStatus } from '../../features/packs/PackStatus';
import { isPlainObject } from '../../contracts/jsonSafety';
import { readParameterCatalog } from '../../contracts/parameterCatalog';
import { EnvironmentStrip } from '../../features/packs/EnvironmentStrip';

function Fields({ label, schema }: { label: string; schema: unknown }) {
  if (!isPlainObject(schema) || !isPlainObject(schema.properties)) return null;
  const names = Object.keys(schema.properties);
  const advanced = new Set(readParameterCatalog(schema)?.filter(item => item.hidden).map(item => item.name));
  const required = new Set(Array.isArray(schema.required) ? schema.required : []);
  return (
    <div>
      <dt className="mb-1 text-xs text-ink-muted">{label}</dt>
      <dd className="m-0 flex flex-wrap gap-1.5">
        {names.length ? names.map(name => (
          <code key={name} className="metric-chip break-all">{name}{required.has(name) ? ' · required' : advanced.has(name) && ' · advanced'}</code>
        )) : 'None'}
      </dd>
    </div>
  );
}

function PackInputs({ workflow }: { workflow: WorkflowListItem }) {
  const [open, setOpen] = useState(false);
  const { data, isError, isFetching } = useQuery({
    queryKey: ['workflow-schema', workflow.workflow_id],
    queryFn: ({ signal }) => getWorkflowSchema(workflow.workflow_id, { signal }),
    enabled: open,
  });
  let preview;
  if (isError) preview = <p role="alert">Could not load Pack inputs.</p>;
  else if (isFetching || !data) preview = <p role="status">Loading Pack inputs…</p>;
  else if ('contract_sha256' in workflow && workflow.contract_sha256 !== data.contract_sha256) {
    preview = <p role="alert">Pack inputs changed. Refresh this page to see the latest fields.</p>;
  } else {
    preview = (
      <dl className="mt-3 space-y-3">
        <Fields label="Configurable parameters" schema={data.config_schema} />
        <Fields label="Sample columns" schema={data.sample_schema.items} />
      </dl>
    );
  }
  return (
    <details className="pt-2 text-[13px]" onToggle={event => setOpen(event.currentTarget.open)}>
      <summary className="font-medium text-ink">Parameters and sample columns</summary>
      {open && preview}
    </details>
  );
}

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
  if (query.isError || !query.data || query.data.workflow.workflow_id !== workflowId) return <p role="alert" className="notice notice-error">Pack metadata unavailable.</p>;
  const { workflow, environment } = query.data;
  const readOnly = isReadOnlyPack(workflow);
  return (
    <div className="mx-auto max-w-6xl space-y-3">
      {!readOnly && <EnvironmentStrip environment={environment} />}
      <Panel>
        <PanelHeader
          title={workflow.name}
          actions={
            readOnly ? null : workflow.ready ? (
              <Button asChild variant="primary">
                <Link to={`/workflows/${encodeURIComponent(workflow.workflow_id)}/new-run`}>{workflow.draft ? 'Resume Draft' : 'New Run'}</Link>
              </Button>
            ) : (
              <Button variant="primary" disabled title={workflow.readiness_reasons?.join(' · ') || 'Pack readiness checks failed'}>
                New Run
              </Button>
            )
          }
        >
          <p className="m-0 mt-0.5 flex flex-wrap items-center gap-2 font-mono text-xs text-ink-muted">
            <code className="metric-chip">{workflow.workflow_id}</code>
            <span>v{workflow.version}</span>
            <PackStatus pack={workflow} />
          </p>
        </PanelHeader>
        <div className="grid gap-4 p-4 @2xl:grid-cols-[minmax(0,1fr)_18rem]">
          <div key={`${workflowId}:${workflow.version}`} className="min-w-0 space-y-3">
            <h3 className="m-0 text-xs font-semibold uppercase tracking-wider text-ink-muted">Scientific contract</h3>
            <p className="m-0 text-sm text-ink-muted">
              {query.data.description || 'Pack-declared inputs, validation hooks, execution and Run Bundle outputs.'}
            </p>
            {!readOnly && !workflow.ready && (
              <p className="notice notice-error" role="alert">
                {workflow.readiness_reasons?.join(' · ') || 'This workflow is unavailable.'}
              </p>
            )}
            <PackInputs workflow={workflow} />
            <CompatibleReferences workflow={workflow} />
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
