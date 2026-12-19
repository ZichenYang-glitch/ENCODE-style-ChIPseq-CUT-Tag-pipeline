import type { EnvironmentReadiness, WorkflowListItem } from '../../api/generated/models';
import { StatusPill } from '../../components/scientific/StatusPill';
import { readinessReason } from './PackStatus';

export function EnvironmentStrip({ environment, workflow }: { environment: EnvironmentReadiness; workflow?: WorkflowListItem }) {
  const ready = environment.container_ready === environment.container_total && environment.reference_ready &&
    environment.issues.every(issue => issue.severity !== 'error');
  return (
    <details aria-label="Environment readiness" className="text-[13px] open:w-full"
      open={!workflow && (environment.issues.length > 0 || !ready)}>
      <summary>
        {workflow ? <>Environment for {workflow.name} · v{workflow.version}</> :
          <StatusPill status={ready ? 'READY' : 'FAILED'} label={ready ? 'Environment Ready' : 'Readiness Blocked'} />}
      </summary>
      <dl className="mt-2 flex flex-wrap gap-x-6 gap-y-3 rounded-xl bg-surface-inset p-4 text-xs [&_dt]:mb-1 [&_dt]:text-ink-muted [&_dd]:font-mono">
        {workflow && <div><dt>Workflow ID</dt><dd>{workflow.workflow_id}</dd></div>}
        <div><dt>Containers</dt><dd>{environment.container_ready}/{environment.container_total}</dd></div>
        <div><dt>Isolation</dt><dd>{environment.isolation_level}</dd></div>
        <div><dt>Cleanup</dt><dd>{environment.cleanup_scope}</dd></div>
        <div><dt>References</dt><dd>{environment.reference_ready ? 'Available' : 'Missing'}</dd></div>
        <div><dt>Intake roots</dt><dd>{environment.intake_root_count}</dd></div>
      </dl>
      {environment.issues.map(issue => {
        const message = issue.message === issue.code ? readinessReason(issue.code) : issue.message;
        return (
          <p key={issue.code + issue.path} className={`notice mt-2 ${issue.severity === 'error' ? 'notice-error' : 'notice-warning'}`}>
            <code>{issue.code}</code>{message && ` · ${message}`}
          </p>
        );
      })}
    </details>
  );
}
