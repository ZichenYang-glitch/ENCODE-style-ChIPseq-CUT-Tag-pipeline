import { useMemo, useState } from 'react';
import { Link } from 'react-router-dom';
import { ArrowRight, Clock, FilePenLine, Search } from 'lucide-react';
import type { WorkflowListResponse } from '../../api/generated/models';
import { StatusPill } from '../../components/scientific/StatusPill';
import { Button } from '../../components/ui/button';
import { EnvironmentStrip } from './EnvironmentStrip';

export function PackCatalog({ data }: { data: WorkflowListResponse }) {
  const [query, setQuery] = useState('');
  const [tier, setTier] = useState('all');
  const [readyOnly, setReadyOnly] = useState(false);
  const workflows = useMemo(
    () =>
      data.workflows.filter(
        (workflow) =>
          (tier === 'all' || workflow.tier === Number(tier)) &&
          (!readyOnly || workflow.ready) &&
          `${workflow.name} ${workflow.workflow_id}`.toLowerCase().includes(query.toLowerCase()),
      ),
    [data.workflows, query, tier, readyOnly],
  );

  return (
    <div className="space-y-3" data-testid="pack-catalog">
      <EnvironmentStrip environment={data.environment} />
      <section className="panel flex flex-wrap items-end gap-3 px-3.5 py-2.5" aria-label="Pack filters">
        <div className="min-w-56 flex-1">
          <label className="label" htmlFor="pack-search">Search Pack</label>
          <div className="relative">
            <Search className="pointer-events-none absolute left-2.5 top-2 text-ink-muted" aria-hidden="true" size={15} />
            <input
              id="pack-search"
              className="input pl-8"
              value={query}
              onChange={(event) => setQuery(event.target.value)}
              placeholder="Name or immutable Pack ID"
            />
          </div>
        </div>
        <div>
          <label className="label" htmlFor="tier-filter">Tier</label>
          <select id="tier-filter" className="input w-44" value={tier} onChange={(event) => setTier(event.target.value)}>
            <option value="all">All tiers</option>
            <option value="1">Tier 1 Standard</option>
            <option value="2">Tier 2 Qualified</option>
          </select>
        </div>
        <label className="flex min-h-8 cursor-pointer items-center gap-2 rounded-md border border-border-hairline bg-surface-inset/50 px-2.5 text-xs font-medium text-ink transition-colors hover:border-border-strong">
          <input
            type="checkbox"
            className="size-4 accent-accent"
            checked={readyOnly}
            onChange={(event) => setReadyOnly(event.target.checked)}
          />
          <span>Ready only</span>
        </label>
        <span className="ml-auto hidden font-mono text-[11px] text-ink-muted tnum sm:inline">
          {workflows.length}/{data.workflows.length} packs
        </span>
      </section>

      <div className="grid gap-3 xl:grid-cols-2">
        {workflows.map((workflow) => (
          <article
            key={workflow.workflow_id}
            className={`panel flex h-full flex-col justify-between overflow-hidden border-t-2 transition-colors ${
              workflow.ready ? 'border-t-accent' : 'border-t-status-failed'
            }`}
          >
            <div className="space-y-3 p-3.5">
              <div className="flex flex-wrap items-start justify-between gap-2">
                <div className="min-w-0">
                  <div className="flex flex-wrap items-center gap-2">
                    <h2 className="m-0 text-base font-semibold tracking-tight text-ink">{workflow.name}</h2>
                    <StatusPill status={workflow.ready ? 'READY' : 'FAILED'} label={workflow.ready ? 'Ready' : 'Inspect Readiness'} />
                  </div>
                  <p className="mb-0.5 mt-1 flex flex-wrap items-center gap-1.5 text-xs text-ink-muted">
                    <code className="metric-chip">{workflow.workflow_id}</code>
                    <span aria-hidden="true">·</span>
                    <span>{workflow.upstream || 'Local Pack'}</span>
                    <span aria-hidden="true">·</span>
                    <span className="font-mono tnum">v{workflow.version}</span>
                  </p>
                </div>
                <span className="shrink-0 rounded border border-border-hairline bg-surface-inset px-2 py-0.5 text-[11px] font-medium text-ink-muted">
                  Tier {workflow.tier} {workflow.tier === 1 ? 'Standard' : 'Qualified'}
                </span>
              </div>

              <dl className="m-0 grid grid-cols-2 gap-2 rounded-md border border-border-hairline bg-surface-inset/45 p-2.5 text-xs sm:grid-cols-4">
                <div>
                  <dt className="text-[11px] text-ink-muted">Engine</dt>
                  <dd className="mt-0.5 font-mono font-medium text-ink">{workflow.engine}</dd>
                </div>
                <div className="sm:col-span-1">
                  <dt className="text-[11px] text-ink-muted">Hooks</dt>
                  <dd className="mt-1 flex flex-wrap gap-1">
                    {workflow.hooks.length > 0 ? (
                      workflow.hooks.map((hookName) => (
                        <span key={hookName} className="rounded border border-border-hairline bg-surface px-1 py-px font-mono text-[10px] text-ink">
                          {hookName}
                        </span>
                      ))
                    ) : (
                      <span className="font-mono text-ink-muted">none</span>
                    )}
                  </dd>
                </div>
                <div>
                  <dt className="text-[11px] text-ink-muted">Offline</dt>
                  <dd className="mt-0.5">
                    <StatusPill status={workflow.offline_ready ? 'READY' : 'FAILED'} label={workflow.offline_ready ? 'Ready' : 'Missing assets'} />
                  </dd>
                </div>
                <div>
                  <dt className="text-[11px] text-ink-muted">Reference</dt>
                  <dd className="mt-0.5">
                    <StatusPill status={workflow.reference_ready ? 'READY' : 'FAILED'} label={workflow.reference_ready ? 'Available' : 'Missing'} />
                  </dd>
                </div>
              </dl>

              {workflow.readiness_reasons && workflow.readiness_reasons.length > 0 && (
                <p className="notice notice-warning m-0">{workflow.readiness_reasons.join(' · ')}</p>
              )}

              {workflow.draft && (
                <div className="flex flex-wrap items-center gap-2 rounded-md border border-border-hairline bg-surface-selected/60 px-2.5 py-1.5 text-xs text-ink-muted">
                  <Clock aria-hidden="true" size={13} className="shrink-0 text-accent" />
                  <span>
                    Server draft · <strong className="metric text-ink">{workflow.draft.sample_count}</strong> samples · updated{' '}
                    <span className="metric text-ink">{workflow.draft.updated_at}</span>
                  </span>
                </div>
              )}
            </div>

            <div className="flex flex-wrap items-center justify-end gap-2 border-t border-border-hairline bg-surface-inset/35 px-3.5 py-2">
              {workflow.ready ? (
                <>
                  <Button asChild size="sm">
                    <Link to={`/workflows/${encodeURIComponent(workflow.workflow_id)}`}>
                      Inspect Pack <ArrowRight aria-hidden="true" size={13} />
                    </Link>
                  </Button>
                  <Button asChild variant="primary" size="sm">
                    <Link to={`/workflows/${encodeURIComponent(workflow.workflow_id)}/new-run`}>
                      <FilePenLine aria-hidden="true" size={13} />
                      {workflow.draft ? 'Resume Draft' : 'New Run'}
                    </Link>
                  </Button>
                </>
              ) : (
                <>
                  <Button asChild variant="primary" size="sm">
                    <Link to={`/workflows/${encodeURIComponent(workflow.workflow_id)}`}>
                      Inspect Readiness <ArrowRight aria-hidden="true" size={13} />
                    </Link>
                  </Button>
                  <Button variant="secondary" size="sm" disabled>
                    <FilePenLine aria-hidden="true" size={13} />
                    {workflow.draft ? 'Resume Draft' : 'New Run'}
                  </Button>
                </>
              )}
            </div>
          </article>
        ))}
      </div>

      {workflows.length === 0 && (
        <div className="empty-state">
          <p className="m-0 font-medium text-ink">No Packs match these filters.</p>
          <p className="m-0 text-xs">Clear the search query or switch Tier / Ready filters to view all installed Packs.</p>
        </div>
      )}
    </div>
  );
}
