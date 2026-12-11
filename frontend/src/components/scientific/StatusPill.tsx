import type { TaskExecution } from '../../api/generated/models';
import { cn } from '../../lib/utils';

export type ScientificStatus = TaskExecution | 'PUBLISHED' | 'FILTERED' | 'RECONCILING' | 'CANCELLED' | 'PUBLISHING' | 'READY' | 'DEFERRED' | 'UNINDEXABLE' | 'SOURCE_TOO_LARGE';

const labels: Record<ScientificStatus, string> = {
  PENDING: 'Pending', RUNNING: 'Running', SUCCEEDED: 'Succeeded', CACHED: 'Cached', FAILED: 'Failed',
  ABORTED: 'Aborted', INTERRUPTED: 'Interrupted', UNKNOWN: 'Unknown', PUBLISHED: 'Published',
  FILTERED: 'Filtered Upstream', RECONCILING: 'Reconciling', CANCELLED: 'Cancelled', PUBLISHING: 'Publishing',
  READY: 'Ready', DEFERRED: 'Deferred Cache', UNINDEXABLE: 'Unindexable', SOURCE_TOO_LARGE: 'Source Too Large',
};

const tones: Record<ScientificStatus, string> = {
  PENDING: 'text-status-unassigned', UNKNOWN: 'text-status-unassigned',
  RUNNING: 'text-status-running', PUBLISHING: 'text-status-running',
  SUCCEEDED: 'text-status-published', PUBLISHED: 'text-status-published', READY: 'text-status-published',
  CACHED: 'text-status-cached', FAILED: 'text-status-failed', ABORTED: 'text-status-failed',
  UNINDEXABLE: 'text-status-failed', SOURCE_TOO_LARGE: 'text-status-failed',
  INTERRUPTED: 'text-status-reconciling', RECONCILING: 'text-status-reconciling', CANCELLED: 'text-status-reconciling',
  FILTERED: 'text-status-filtered', DEFERRED: 'text-status-filtered',
};

export function StatusGlyph({ status, className }: { status: ScientificStatus; className?: string }) {
  const common = { width: 12, height: 12, viewBox: '0 0 12 12', className: cn('inline-block shrink-0', className), 'aria-hidden': true } as const;
  if (['SUCCEEDED', 'PUBLISHED', 'READY'].includes(status)) return <svg {...common}><circle cx="6" cy="6" r="4" fill="currentColor" /></svg>;
  if (status === 'CACHED') return <svg {...common}><circle cx="6" cy="6" r="4" fill="none" stroke="currentColor" strokeWidth="1.5" /><circle cx="6" cy="6" r="1.5" fill="currentColor" /></svg>;
  if (['RUNNING', 'PUBLISHING'].includes(status)) return <svg {...common}><path d="M6 6 V2 A4 4 0 0 1 10 6 Z" fill="currentColor" /><circle cx="6" cy="6" r="4" fill="none" stroke="currentColor" strokeWidth="1.5" /></svg>;
  if (['FAILED', 'ABORTED', 'UNINDEXABLE', 'SOURCE_TOO_LARGE'].includes(status)) return <svg {...common}><path d="m3 3 6 6m0-6-6 6" stroke="currentColor" strokeWidth="1.8" /></svg>;
  if (['FILTERED', 'DEFERRED'].includes(status)) return <svg {...common}><path d="m6 1 5 5-5 5-5-5Z" fill="currentColor" /></svg>;
  if (['INTERRUPTED', 'RECONCILING', 'CANCELLED'].includes(status)) return <svg {...common}><rect x="2" y="2" width="8" height="8" fill="currentColor" /></svg>;
  return <svg {...common}><rect x="2.5" y="2.5" width="7" height="7" fill="none" stroke="currentColor" strokeWidth="1.5" /></svg>;
}

export function statusTone(status: ScientificStatus): string {
  return tones[status];
}

export function runStateToStatus(state: string): ScientificStatus {
  if (state === 'succeeded') return 'SUCCEEDED';
  if (state === 'failed' || state === 'verification_failed') return 'FAILED';
  if (state === 'publishing') return 'PUBLISHING';
  if (state === 'reconciling' || state === 'cancelling') return 'RECONCILING';
  if (state === 'cancelled') return 'CANCELLED';
  if (state === 'running' || state === 'validating' || state === 'verifying') return 'RUNNING';
  return 'PENDING';
}

export function StatusPill({ status, label, className }: { status: ScientificStatus; label?: string; className?: string }) {
  const text = label ?? labels[status];
  return (
    <span className={cn('inline-flex items-center gap-1.5 whitespace-nowrap text-xs font-medium', tones[status], className)}>
      <StatusGlyph status={status} />
      <span>{text}</span>
      <span className="sr-only"> status</span>
    </span>
  );
}

export function statusLabel(status: ScientificStatus): string {
  return labels[status];
}
