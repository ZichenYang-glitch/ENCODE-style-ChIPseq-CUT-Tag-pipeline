import type { WorkflowListItem } from '../../api/generated/models';
import { StatusPill } from '../../components/scientific/StatusPill';

export function isReadOnlyPack(pack: WorkflowListItem) {
  return pack.readiness_reasons?.includes('PACK_READ_ONLY') === true;
}

export function PackStatus({ pack }: { pack: WorkflowListItem }) {
  if (isReadOnlyPack(pack)) return <span className="metric-chip text-ink-muted">Read only</span>;
  return <StatusPill status={pack.ready ? 'READY' : 'FAILED'} label={pack.ready ? 'Ready' : 'Blocked'} />;
}
