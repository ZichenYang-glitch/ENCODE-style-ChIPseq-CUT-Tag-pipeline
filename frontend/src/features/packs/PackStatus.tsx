import { Eye } from 'lucide-react';
import type { WorkflowListItem } from '../../api/generated/models';
import { StatusPill } from '../../components/scientific/StatusPill';

export function packEntry(pack: WorkflowListItem) {
  const details = `/workflows/${encodeURIComponent(pack.workflow_id)}`;
  const readOnly = pack.readiness_reasons?.includes('PACK_READ_ONLY') === true;
  const canRun = pack.ready && !readOnly;
  const status = readOnly ? 'Read only' : canRun ? 'Ready' : 'Needs setup';
  const draftAction = pack.draft ? 'Resume Draft' : 'New Run';
  const action = canRun ? draftAction : readOnly ? 'Inspect Pack' : 'Inspect Readiness';
  // Search and the sidebar can still have the pre-save catalog summary.
  const navigationHint = `${status} · v${pack.version} · ${canRun ? 'Open draft' : action}`;
  const setup = canRun || readOnly ? null : setupMessage(pack);
  return { details, href: canRun ? details + '/new-run' : details, readOnly, canRun, status, action, draftAction, navigationHint, setup };
}

export function readinessReason(code: string) {
  switch (code) {
    case 'RUNTIME_UNAVAILABLE': return 'The workflow runtime is unavailable.';
    case 'REFERENCE_UNAVAILABLE': return 'Required reference data is unavailable.';
    case 'ISOLATION_UNAVAILABLE': return 'Process isolation is unavailable.';
  }
}

function setupMessage(pack: WorkflowListItem) {
  const reasons = pack.readiness_reasons?.map(code => readinessReason(code) ?? `Setup check failed (${code}).`) ?? [];
  if (!reasons.length) {
    if (pack.offline_ready === false) reasons.push('Offline assets are missing.');
    if (pack.reference_ready === false) reasons.push('Required reference data is unavailable.');
  }
  const message = reasons.join(' ') || 'This workflow is unavailable.';
  return `${message} Contact your site administrator.`;
}

export function PackStatus({ entry }: { entry: ReturnType<typeof packEntry> }) {
  if (entry.readOnly) return (
    <span className="inline-flex items-center gap-1.5 text-xs font-medium text-ink-muted">
      <Eye size={14} aria-hidden />{entry.status}
    </span>
  );
  return <StatusPill status={entry.canRun ? 'READY' : 'FILTERED'} label={entry.status} />;
}
