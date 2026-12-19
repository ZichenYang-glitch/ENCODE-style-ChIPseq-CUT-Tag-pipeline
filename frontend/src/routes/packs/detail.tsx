import { useQuery } from '@tanstack/react-query';
import type { RJSFSchema } from '@rjsf/utils';
import { useState } from 'react';
import { Link, useOutletContext, useParams } from 'react-router-dom';
import type { WorkflowListItem } from '../../api/generated/models';
import { getWorkflow, getWorkflowSchema } from '../../api/generated/workflows/workflows';
import { Button } from '../../components/ui/button';
import type { WorkspaceInventory } from '../runs';
import { WorkflowLinks } from './WorkflowLink';
import { isPlainObject } from '../../contracts/jsonSafety';
import type { Parameter } from '../../contracts/parameterCatalog';
import { CompatibleReferences } from '../../features/packs/CompatibleReferences';
import { EnvironmentStrip } from '../../features/packs/EnvironmentStrip';
import { DeclaredOutputs, packEntry, PackGuidance, PackStatus } from '../../features/packs/PackStatus';
import { matchesParameter, parameterQuery, parameterReasons, ParameterSearch, projectedParameters } from '../../features/packs/parameterView';

function fieldLabels(schema: unknown, parameters?: Parameter[] | null) {
  if (!isPlainObject(schema) || !isPlainObject(schema.properties)) return null;
  const advanced = new Set(parameters?.filter(item => item.hidden).map(item => item.name));
  const required = new Set(Array.isArray(schema.required) ? schema.required : []);
  return Object.keys(schema.properties).map(name => {
    if (required.has(name)) return name + ' · required';
    if (advanced.has(name)) return name + ' · advanced';
    return parameters ? name + ' · optional' : name;
  });
}

function Fields({ label, names }: { label: string; names: string[] | null }) {
  if (!names) return null;
  return (
    <div>
      <dt className="mb-1 text-xs text-ink-muted">{label}</dt>
      <dd className="m-0 flex flex-wrap gap-1.5">
        {names.length ? names.map(name => (
          <code key={name} className="metric-chip break-all">{name}</code>
        )) : 'None'}
      </dd>
    </div>
  );
}

function UpstreamParameters({ parameters, schema }: { parameters: Parameter[]; schema: RJSFSchema }) {
  const [search, setSearch] = useState('');
  const query = parameterQuery(search);
  if (parameters.length === 1) {
    const { name, status } = parameters[0];
    return status === 'editable' || status === 'reference' ? null : (
      <p className="mt-2 text-xs text-ink-muted"><code className="metric-chip">--{name}</code> {parameterReasons[status]}</p>
    );
  }
  const matches = query ? parameters.filter(item => {
    const field = schema.properties?.[item.name];
    return matchesParameter(item, query, isPlainObject(field) && field.title);
  }) : [];
  const count = query ? `${matches.length} of ${parameters.length}` : parameters.length;
  function explanation({ name, status }: Parameter) {
    if (status !== 'editable') return parameterReasons[status];
    return Array.isArray(schema.required) && schema.required.includes(name) ? 'Required parameter' : 'Optional parameter';
  }
  return (
    <div className="mt-3">
      <ParameterSearch value={search} onChange={setSearch} summary={`${count} upstream parameters`} />
      {query && !matches.length && <p className="mt-2 text-xs text-ink-muted">No parameters match your search.</p>}
      {matches.length > 0 && (
        <ul aria-label="Matching upstream parameters" tabIndex={0}
          className="mt-1 max-h-60 divide-y divide-border-hairline overflow-y-auto text-xs [overflow-wrap:anywhere]">
          {matches.map(item => (
            <li key={item.name} className="flex flex-wrap items-center justify-between gap-x-3 gap-y-1 py-2">
              <div>
                <code className="font-medium">--{item.name}</code>
                <div className="text-ink-muted">{item.group}{item.hidden && ' · Hidden upstream'}</div>
              </div>
              <span>{explanation(item)}</span>
            </li>
          ))}
        </ul>
      )}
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
  if (!open) preview = null;
  else if (isError) preview = <p role="alert">Could not load Pack inputs.</p>;
  else if (isFetching || !data) preview = <p role="status">Loading Pack inputs…</p>;
  else if ('contract_sha256' in workflow && workflow.contract_sha256 !== data.contract_sha256) {
    preview = <p role="alert">Pack inputs changed. Refresh this page to see the latest fields.</p>;
  } else {
    const parameters = isPlainObject(data.config_schema) ? projectedParameters(data.config_schema) : null;
    const references = parameters?.filter(item => item.status === 'reference');
    preview = (
      <>
        <dl className="mt-3 space-y-3">
          <Fields label="Sample columns" names={fieldLabels(data.sample_schema.items)} />
          {!!references?.length && <Fields label={parameterReasons.reference} names={references.map(item => item.name)} />}
          <Fields label="Configurable parameters" names={fieldLabels(data.config_schema, parameters)} />
        </dl>
        {parameters && <UpstreamParameters parameters={parameters} schema={data.config_schema} />}
      </>
    );
  }
  return (
    <details className="pt-2 text-[13px]" onToggle={event => setOpen(event.currentTarget.open)}>
      <summary className="font-medium text-ink">Parameters and sample columns</summary>
      {preview}
    </details>
  );
}

export function PackDetailPage() {
  const inventory = useOutletContext<WorkspaceInventory | null>();
  const { workflowId = '' } = useParams();
  const query = useQuery({
    queryKey: ['workflow', workflowId],
    queryFn: () => getWorkflow(workflowId),
    enabled: Boolean(workflowId),
    // A draft may have been saved since the last visit, even inside staleTime.
    refetchOnMount: 'always',
  });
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
  const entry = packEntry(workflow);
  const related = inventory?.runs.filter(run => run.workflow_id === workflowId) ?? [];
  return (
    <div className="grid items-start gap-8 @3xl:grid-cols-[28%_minmax(0,1fr)] @4xl:gap-14">
      <nav aria-label="Browse workflows" className="hidden space-y-1 @3xl:block">
        {inventory && <WorkflowLinks workflows={inventory.workflows} />}
      </nav>
      <section className="space-y-5">
        <header className="flex flex-wrap items-center justify-between gap-3">
          <div>
            <h1>{workflow.name}</h1>
            <p className="mt-1 flex flex-wrap items-center gap-2 text-xs text-ink-muted">
              v{workflow.version} <PackStatus entry={entry} />
            </p>
          </div>
          {entry.canRun ? (
            <Button asChild variant="primary"><Link to={entry.href}>{entry.action}</Link></Button>
          ) : !entry.readOnly && !entry.draftLink && (
            <Button disabled aria-describedby="setup-message">{entry.draftAction}</Button>
          )}
        </header>
        {query.data.description && <p className="text-sm text-ink-muted">{query.data.description}</p>}
        {entry.canRun ? <p className="text-[13px] text-ink-muted"><PackGuidance entry={entry} /></p> : (
          <div className={entry.readOnly ? 'notice' : 'notice notice-warning'} role={entry.setup ? 'alert' : undefined} id="setup-message">
            <PackGuidance entry={entry} />
            <p className="mt-1">
              <Link className="font-medium text-accent underline underline-offset-2" to="/workflows">Choose another workflow</Link>
              {' '}and turn on <strong>Ready only</strong> to find one you can run.
            </p>
          </div>
        )}
        <div key={workflowId + ':' + workflow.version} className="divide-y divide-border-hairline border-y border-border-hairline [&>details]:py-4">
          <PackInputs workflow={workflow} />
          <CompatibleReferences workflow={workflow} preview={entry.readOnly} />
          <dl className="py-4 text-[13px]"><DeclaredOutputs workflow={workflow} /></dl>
          {!entry.readOnly && <EnvironmentStrip environment={environment} workflow={workflow} />}
          <details className="text-[13px]">
            <summary>Workflow details</summary>
            <dl className="mt-2 space-y-2 text-xs [&_dt]:text-ink-muted">
              <div><dt>Workflow ID</dt><dd>{workflow.workflow_id}</dd></div>
              {workflow.upstream && <div><dt>Upstream</dt><dd>{workflow.upstream}</dd></div>}
              <div><dt>Engine</dt><dd>{workflow.engine}</dd></div>
              <div><dt>Qualified hooks</dt><dd>{workflow.hooks.join(', ') || 'None'}</dd></div>
              <div><dt>Tier</dt><dd>{workflow.tier}</dd></div>
            </dl>
          </details>
        </div>
        {!!related.length && (
          <Link className="inline-block font-medium text-focus-ring hover:underline"
            to={'/runs?workflow=' + encodeURIComponent(workflowId)}>
            View runs for this workflow
          </Link>
        )}
      </section>
    </div>
  );
}
