import { useState } from 'react';
import { Link } from 'react-router-dom';
import { ArrowRight, Search } from 'lucide-react';
import type { WorkflowListResponse } from '../../api/generated/models';
import { StatusPill } from '../../components/scientific/StatusPill';
import { Button } from '../../components/ui/button';
import { isReadOnlyPack, PackStatus } from './PackStatus';
import { EnvironmentStrip } from './EnvironmentStrip';

export function PackCatalog({ data }: { data: WorkflowListResponse }) {
  const [query, setQuery] = useState('');
  const [tier, setTier] = useState('all');
  const [readyOnly, setReadyOnly] = useState(false);
  const workflows = data.workflows.filter(
    workflow => (tier === 'all' || workflow.tier === Number(tier)) &&
      (!readyOnly || workflow.ready) &&
      `${workflow.name} ${workflow.workflow_id}`.toLowerCase().includes(query.trim().toLowerCase()),
  );

  return (
    <div className="space-y-6" data-testid="pack-catalog">
      <header className="flex flex-wrap items-center justify-between gap-3">
        <h1>Workflow packs</h1>
        <EnvironmentStrip environment={data.environment} />
      </header>

      <section className="flex flex-wrap items-center gap-3" aria-label="Pack filters">
        <label className="relative min-w-48 flex-1">
          <span className="sr-only">Search Pack</span>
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
        {workflows.map(workflow => {
          const path = `/workflows/${encodeURIComponent(workflow.workflow_id)}`;
          const readOnly = isReadOnlyPack(workflow);
          const action = workflow.draft ? 'Resume Draft' : 'New Run';
          return (
            <article key={workflow.workflow_id} className="flex flex-wrap items-center justify-between gap-4 py-6">
              <div className="flex min-w-0 flex-[1_1_22rem] flex-col items-start gap-2">
                <div className="flex flex-wrap items-center gap-2.5">
                  <h2 className="text-[17px] font-semibold tracking-tight">{workflow.name}</h2>
                  <code className="metric text-ink-muted">v{workflow.version}</code>
                  <PackStatus pack={workflow} />
                </div>
                {workflow.draft && (
                  <p className="text-[13px]">
                    Draft · <strong className="font-mono">{workflow.draft.sample_count}</strong> {workflow.draft.sample_count === 1 ? 'record' : 'records'}
                    <span className="ml-2 text-xs text-ink-muted">Updated {workflow.draft.updated_at}</span>
                  </p>
                )}
                {!readOnly && !!workflow.readiness_reasons?.length && <p className="notice notice-warning">{workflow.readiness_reasons.join(' · ')}</p>}
                <details open={!readOnly && (!workflow.ready || !workflow.reference_ready || !workflow.offline_ready)} className="text-[13px]">
                  <summary>{workflow.workflow_id} · Tier {workflow.tier} {workflow.tier === 1 ? 'Standard' : 'Qualified'}</summary>
                  <dl className="mt-3 flex flex-wrap gap-x-7 gap-y-3 text-xs [&_dt]:mb-1 [&_dt]:text-ink-muted">
                    <div><dt>Engine</dt><dd>{workflow.engine}</dd></div>
                    {workflow.upstream && <div><dt>Upstream</dt><dd>{workflow.upstream}</dd></div>}
                    <div><dt>Hooks</dt><dd>{workflow.hooks.join(', ') || 'None'}</dd></div>
                    {!readOnly && <>
                      <div><dt>Offline</dt><dd><StatusPill status={workflow.offline_ready ? 'READY' : 'FAILED'} label={workflow.offline_ready ? 'Ready' : 'Missing assets'} /></dd></div>
                      <div><dt>Reference</dt><dd><StatusPill status={workflow.reference_ready ? 'READY' : 'FAILED'} label={workflow.reference_ready ? 'Available' : 'Missing'} /></dd></div>
                    </>}
                  </dl>
                </details>
              </div>
              <div className="flex flex-wrap items-center gap-2">
                <Button asChild variant={workflow.ready ? 'ghost' : 'primary'}>
                  <Link to={path}>{workflow.ready || readOnly ? 'Inspect Pack' : 'Inspect Readiness'}</Link>
                </Button>
                {readOnly ? null : workflow.ready ? (
                  <Button asChild variant="primary">
                    <Link to={path + '/new-run'}>{action} <ArrowRight aria-hidden size={15} /></Link>
                  </Button>
                ) : <Button disabled>{action}</Button>}
              </div>
            </article>
          );
        })}
        {workflows.length === 0 && <p className="empty-state">No workflows match these filters.</p>}
      </div>
    </div>
  );
}
