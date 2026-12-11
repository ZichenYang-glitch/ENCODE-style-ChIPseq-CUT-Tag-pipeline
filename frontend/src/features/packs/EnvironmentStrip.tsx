import type { EnvironmentReadiness } from '../../api/generated/models';
import { StatusPill } from '../../components/scientific/StatusPill';

export function EnvironmentStrip({ environment, compact = false }: { environment: EnvironmentReadiness; compact?: boolean }) {
  const ready = environment.issues.every((issue) => issue.severity !== 'error');
  return (
    <section aria-label="Environment readiness" className="panel px-3 py-2">
      <div className="flex flex-wrap items-center gap-x-5 gap-y-2">
        <StatusPill status={ready ? 'READY' : 'FAILED'} label={ready ? 'Environment Ready' : 'Readiness Blocked'} />
        <span className="text-xs text-ink-muted">Containers <strong className="metric text-ink">{environment.container_ready}/{environment.container_total}</strong></span>
        <span className="text-xs text-ink-muted">Isolation <strong className="metric text-ink">{environment.isolation_level}</strong></span>
        <span className="text-xs text-ink-muted">Cleanup <strong className="metric text-ink">{environment.cleanup_scope}</strong></span>
        <span className="text-xs text-ink-muted">References <strong className="text-ink">{environment.reference_ready ? 'Available' : 'Missing'}</strong></span>
        <span className="text-xs text-ink-muted">Intake roots <strong className="metric text-ink">{environment.intake_root_count}</strong></span>
      </div>
      {!compact && environment.issues.length > 0 && (
        <details className="mt-2 border-t border-border-hairline pt-2">
          <summary className="cursor-pointer text-xs font-medium text-ink-muted">{environment.issues.length} readiness finding(s)</summary>
          <ul className="mb-0 mt-2 pl-5 text-xs text-ink-muted">
            {environment.issues.map((issue) => <li key={`${issue.code}-${issue.path}`}><strong>{issue.code}</strong> · {issue.message}</li>)}
          </ul>
        </details>
      )}
    </section>
  );
}
