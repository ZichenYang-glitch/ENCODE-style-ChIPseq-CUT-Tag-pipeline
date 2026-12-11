import type { EnvironmentReadiness } from '../../api/generated/models';
import { StatusPill } from '../../components/scientific/StatusPill';

export function EnvironmentStrip({ environment, compact = false }: { environment: EnvironmentReadiness; compact?: boolean }) {
  const ready = environment.issues.every((issue) => issue.severity !== 'error');
  return (
    <section
      aria-label="Environment readiness"
      className={`panel border-l-[3px] px-3.5 py-2.5 ${ready ? 'border-l-status-published' : 'border-l-status-failed'}`}
    >
      <div className="flex flex-wrap items-center gap-x-4 gap-y-2">
        <span className={`inline-flex items-center rounded border px-2 py-0.5 ${ready ? 'tone-published' : 'tone-failed'}`}>
          <StatusPill status={ready ? 'READY' : 'FAILED'} label={ready ? 'Environment Ready' : 'Readiness Blocked'} />
        </span>
        <div className="flex flex-wrap items-center gap-x-4 gap-y-1.5 text-xs text-ink-muted">
          <span className="inline-flex items-center gap-1.5">
            <span>Containers</span>
            <strong className="metric-chip font-semibold">{environment.container_ready}/{environment.container_total}</strong>
          </span>
          <span aria-hidden="true" className="hidden h-3.5 w-px bg-border-hairline sm:inline-block" />
          <span className="inline-flex items-center gap-1.5">
            <span>Isolation</span>
            <strong className="metric-chip font-semibold">{environment.isolation_level}</strong>
          </span>
          <span aria-hidden="true" className="hidden h-3.5 w-px bg-border-hairline sm:inline-block" />
          <span className="inline-flex items-center gap-1.5">
            <span>Cleanup</span>
            <strong className="metric-chip font-semibold">{environment.cleanup_scope}</strong>
          </span>
          <span aria-hidden="true" className="hidden h-3.5 w-px bg-border-hairline sm:inline-block" />
          <span className="inline-flex items-center gap-1.5">
            <span>References</span>
            <strong className={`metric-chip font-semibold ${environment.reference_ready ? 'text-status-published' : 'text-status-failed'}`}>
              {environment.reference_ready ? 'Available' : 'Missing'}
            </strong>
          </span>
          <span aria-hidden="true" className="hidden h-3.5 w-px bg-border-hairline sm:inline-block" />
          <span className="inline-flex items-center gap-1.5">
            <span>Intake roots</span>
            <strong className="metric-chip font-semibold">{environment.intake_root_count}</strong>
          </span>
        </div>
      </div>
      {!compact && environment.issues.length > 0 && (
        <details className="mt-2.5 border-t border-border-hairline pt-2">
          <summary className="cursor-pointer text-xs font-medium text-status-filtered">
            {environment.issues.length} readiness finding(s)
          </summary>
          <ul className="mb-0 mt-2 space-y-1 pl-5 text-xs text-ink-muted">
            {environment.issues.map((issue) => (
              <li key={`${issue.code}-${issue.path}`}>
                <strong className="font-mono text-ink">{issue.code}</strong> · {issue.message}
              </li>
            ))}
          </ul>
        </details>
      )}
    </section>
  );
}
