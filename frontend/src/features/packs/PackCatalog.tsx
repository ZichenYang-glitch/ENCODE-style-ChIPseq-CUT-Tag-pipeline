import { useState } from 'react';
import { Link } from 'react-router-dom';
import { Activity, Plus, Search } from 'lucide-react';
import type { WorkflowListResponse } from '../../api/generated/models';
import { StatusPill } from '../../components/scientific/StatusPill';
import { Button } from '../../components/ui/button';
import { DeclaredOutputs, packEntry, PackGuidance, PackStatus } from './PackStatus';
import { workflowHints } from './listHints';
import { EnvironmentStrip } from './EnvironmentStrip';

export function PackCatalog({ data }: { data: WorkflowListResponse }) {
  const [query, setQuery] = useState('');
  const [tier, setTier] = useState('all');
  const [readyOnly, setReadyOnly] = useState(false);
  const hints = workflowHints(data.workflows);
  const catalog = data.workflows.map(workflow => ({ workflow, entry: packEntry(workflow) }));
  const workflows = catalog.filter(
    ({ workflow, entry }) => (tier === 'all' || workflow.tier === Number(tier)) &&
      (!readyOnly || entry.canRun) &&
      `${workflow.name} ${workflow.workflow_id}`.toLowerCase().includes(query.trim().toLowerCase()),
  );
  const readyCount = workflows.filter(({ entry }) => entry.canRun).length;

  return (
    <div className="space-y-6" data-testid="pack-catalog">
      <header>
        <h1>Workflows</h1>
        {workflows.length > 0 && (
          <p className="mt-1 text-sm text-ink-muted" role="status">
            {readyCount} of {workflows.length} ready.
          </p>
        )}
      </header>

      <section className="flex flex-wrap items-center gap-3" aria-label="Workflow filters">
        <label className="relative min-w-48 flex-1">
          <span className="sr-only">Search workflows</span>
          <Search className="pointer-events-none absolute left-3 top-2.5 text-ink-muted" aria-hidden size={16} />
          <input className="input pl-9" value={query} onChange={event => setQuery(event.target.value)} placeholder="Search by name or ID" />
        </label>
        <select aria-label="Tier" className="input w-44" value={tier} onChange={event => setTier(event.target.value)}>
          <option value="all">All tiers</option>
          <option value="1">Tier 1 Standard</option>
          <option value="2">Tier 2 Qualified</option>
        </select>
        <label className="flex min-h-9 cursor-pointer items-center gap-2 px-1 text-[13px]">
          <input type="checkbox" role="switch" checked={readyOnly} onChange={event => setReadyOnly(event.target.checked)} />
          Ready only
        </label>
      </section>

      <div className="divide-y divide-border-hairline border-y border-border-hairline">
        {workflows.map(({ workflow, entry }) => (
          <article key={workflow.workflow_id} className="flex flex-wrap items-center justify-between gap-3 py-5">
            <Activity className="mt-1 shrink-0 self-start text-status-running max-sm:hidden" size={21} strokeWidth={1.6} aria-hidden />
            <div className="flex min-w-0 flex-[1_1_22rem] flex-col items-start gap-1.5 [overflow-wrap:anywhere]">
              <div className="flex flex-wrap items-center gap-2.5">
                <h2 className="text-[17px] font-semibold tracking-tight">{workflow.name}</h2>
                <code className="metric text-ink-muted">v{workflow.version}</code>
                {hints.has(workflow.workflow_id) && <span className="text-xs text-ink-muted">{hints.get(workflow.workflow_id)}</span>}
                <PackStatus entry={entry} />
              </div>
              {workflow.draft && !entry.readOnly && (
                <p className="text-[13px]">
                  Draft · <strong className="font-mono">{workflow.draft.sample_count}</strong> {workflow.draft.sample_count === 1 ? 'record' : 'records'}
                  <span className="ml-2 text-xs text-ink-muted">Updated {workflow.draft.updated_at}</span>
                </p>
              )}
              {!entry.canRun && <div className="text-[13px]"><PackGuidance entry={entry} /></div>}
              <details className="max-w-full text-[13px]">
                <summary>Details and outputs</summary>
                {entry.canRun && <p className="mt-2"><PackGuidance entry={entry} /></p>}
                <dl className="mt-3 flex flex-wrap gap-x-7 gap-y-3 text-xs [&_dt]:mb-1 [&_dt]:text-ink-muted">
                  <div><dt>Workflow ID</dt><dd>{workflow.workflow_id}</dd></div>
                  <div><dt>Tier</dt><dd>{workflow.tier} {workflow.tier === 1 ? 'Standard' : 'Qualified'}</dd></div>
                  <div><dt>Engine</dt><dd>{workflow.engine}</dd></div>
                  {workflow.upstream && <div><dt>Upstream</dt><dd>{workflow.upstream}</dd></div>}
                  <div><dt>Hooks</dt><dd>{workflow.hooks.join(', ') || 'None'}</dd></div>
                  <DeclaredOutputs workflow={workflow} />
                  {!entry.readOnly && <>
                    <div><dt>Offline</dt><dd><StatusPill status={workflow.offline_ready ? 'READY' : 'FAILED'} label={workflow.offline_ready ? 'Ready' : 'Missing assets'} /></dd></div>
                    <div><dt>Reference</dt><dd><StatusPill status={workflow.reference_ready ? 'READY' : 'FAILED'} label={workflow.reference_ready ? 'Available' : 'Missing'} /></dd></div>
                  </>}
                </dl>
              </details>
            </div>
            <div className="flex flex-wrap items-center gap-2">
              {entry.canRun && (
                <Button asChild variant="ghost">
                  <Link to={entry.details}>View workflow</Link>
                </Button>
              )}
              <Button asChild variant={entry.canRun ? 'primary' : 'secondary'}>
                <Link to={entry.href}>{entry.canRun && !workflow.draft && <Plus aria-hidden size={15} />}{entry.action}</Link>
              </Button>
            </div>
          </article>
        ))}
        {workflows.length === 0 && <p className="empty-state">No workflows match these filters.</p>}
      </div>
      {/* listWorkflows reports the environment of the first (default) workflow. */}
      {catalog[0] && !catalog[0].entry.readOnly && (
        <EnvironmentStrip environment={data.environment} workflow={catalog.length > 1 ? catalog[0].workflow : undefined} />
      )}
    </div>
  );
}
