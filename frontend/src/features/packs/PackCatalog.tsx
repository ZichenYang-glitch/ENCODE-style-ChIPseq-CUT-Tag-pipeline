import { useMemo, useState } from 'react';
import { Link } from 'react-router-dom';
import { ArrowRight, FilePenLine, Search } from 'lucide-react';
import type { WorkflowListResponse } from '../../api/generated/models';
import { StatusPill } from '../../components/scientific/StatusPill';
import { Button } from '../../components/ui/button';
import { EnvironmentStrip } from './EnvironmentStrip';

export function PackCatalog({ data }: { data: WorkflowListResponse }) {
  const [query, setQuery] = useState('');
  const [tier, setTier] = useState('all');
  const [readyOnly, setReadyOnly] = useState(false);
  const workflows = useMemo(() => data.workflows.filter((workflow) =>
    (tier === 'all' || workflow.tier === Number(tier)) && (!readyOnly || workflow.ready) &&
    `${workflow.name} ${workflow.workflow_id}`.toLowerCase().includes(query.toLowerCase())), [data.workflows, query, tier, readyOnly]);
  return (
    <div className="space-y-3" data-testid="pack-catalog">
      <EnvironmentStrip environment={data.environment} />
      <section className="panel flex flex-wrap items-end gap-2 p-3" aria-label="Pack filters">
        <div className="min-w-56 flex-1">
          <label className="label" htmlFor="pack-search">Search Pack</label>
          <div className="relative"><Search className="absolute left-2 top-2 text-ink-muted" aria-hidden="true" size={15} /><input id="pack-search" className="input pl-7" value={query} onChange={(event) => setQuery(event.target.value)} placeholder="Name or immutable Pack ID" /></div>
        </div>
        <div><label className="label" htmlFor="tier-filter">Tier</label><select id="tier-filter" className="input w-40" value={tier} onChange={(event) => setTier(event.target.value)}><option value="all">All tiers</option><option value="1">Tier 1 Standard</option><option value="2">Tier 2 Qualified</option></select></div>
        <label className="flex min-h-8 items-center gap-2 text-xs"><input type="checkbox" className="size-4 accent-accent" checked={readyOnly} onChange={(event) => setReadyOnly(event.target.checked)} /> Ready only</label>
      </section>
      <div className="grid gap-2 xl:grid-cols-2">
        {workflows.map((workflow) => (
          <article key={workflow.workflow_id} className="panel p-3">
            <div className="flex flex-wrap items-start justify-between gap-2">
              <div className="min-w-0">
                <div className="flex flex-wrap items-center gap-2"><h2 className="m-0 text-base font-semibold">{workflow.name}</h2><StatusPill status={workflow.ready ? 'READY' : 'FAILED'} label={workflow.ready ? 'Ready' : 'Inspect Readiness'} /></div>
                <p className="mb-1 mt-1 font-mono text-xs text-ink-muted">{workflow.workflow_id}</p>
                <p className="m-0 text-xs text-ink-muted">{workflow.upstream || 'Local Pack'} · locked {workflow.version}</p>
              </div>
              <span className="rounded-md border border-border-hairline px-2 py-1 text-xs">Tier {workflow.tier} {workflow.tier === 1 ? 'Standard' : 'Qualified'}</span>
            </div>
            <dl className="my-3 grid grid-cols-2 gap-2 text-xs sm:grid-cols-4">
              <div><dt className="text-ink-muted">Engine</dt><dd className="metric">{workflow.engine}</dd></div>
              <div><dt className="text-ink-muted">Hooks</dt><dd className="metric">{workflow.hooks.join(' · ') || 'none'}</dd></div>
              <div><dt className="text-ink-muted">Offline</dt><dd><StatusPill status={workflow.offline_ready ? 'READY' : 'FAILED'} label={workflow.offline_ready ? 'Ready' : 'Missing assets'} /></dd></div>
              <div><dt className="text-ink-muted">Reference</dt><dd><StatusPill status={workflow.reference_ready ? 'READY' : 'FAILED'} label={workflow.reference_ready ? 'Available' : 'Missing'} /></dd></div>
            </dl>
            {workflow.readiness_reasons && workflow.readiness_reasons.length > 0 && <p className="notice notice-warning">{workflow.readiness_reasons.join(' · ')}</p>}
            {workflow.draft && <p className="text-xs text-ink-muted">Server draft · <span className="metric">{workflow.draft.sample_count}</span> samples · updated {workflow.draft.updated_at}</p>}
            <div className="mt-3 flex flex-wrap justify-end gap-2">
              {workflow.ready ? (
                <>
                  <Button asChild size="sm"><Link to={`/workflows/${encodeURIComponent(workflow.workflow_id)}`}>Inspect Pack <ArrowRight aria-hidden="true" size={13} /></Link></Button>
                  <Button asChild variant="primary" size="sm"><Link to={`/workflows/${encodeURIComponent(workflow.workflow_id)}/new-run`}><FilePenLine aria-hidden="true" size={13} />{workflow.draft ? 'Resume Draft' : 'New Run'}</Link></Button>
                </>
              ) : (
                <>
                  <Button asChild variant="primary" size="sm"><Link to={`/workflows/${encodeURIComponent(workflow.workflow_id)}`}>Inspect Readiness <ArrowRight aria-hidden="true" size={13} /></Link></Button>
                  <Button variant="secondary" size="sm" disabled><FilePenLine aria-hidden="true" size={13} />{workflow.draft ? 'Resume Draft' : 'New Run'}</Button>
                </>
              )}
            </div>
          </article>
        ))}
      </div>
      {workflows.length === 0 && <p className="panel p-6 text-center text-sm text-ink-muted">No Packs match these filters.</p>}
    </div>
  );
}
