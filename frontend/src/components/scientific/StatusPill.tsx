import { RotateCcw, TriangleAlert } from 'lucide-react';
import type { RunRecord, TaskExecution } from '../../api/generated/models';
import { hasResumeTarget } from '../../domain/run';
import { cn } from '../../lib/utils';

export type ScientificStatus = TaskExecution | 'VERIFICATION_FAILED' | 'RESUMABLE' | 'PUBLISHED' | 'FILTERED'
  | 'RECONCILING' | 'CANCELLED' | 'PUBLISHING' | 'READY' | 'DEFERRED' | 'UNINDEXABLE' | 'SOURCE_TOO_LARGE';

const labels: Record<ScientificStatus, string> = {
  PENDING: 'Pending', RUNNING: 'Running', SUCCEEDED: 'Succeeded', CACHED: 'Cached', FAILED: 'Failed',
  ABORTED: 'Aborted', INTERRUPTED: 'Interrupted', UNKNOWN: 'Unknown', PUBLISHED: 'Published',
  FILTERED: 'Filtered Upstream', RECONCILING: 'Reconciling', CANCELLED: 'Cancelled', PUBLISHING: 'Publishing',
  VERIFICATION_FAILED: 'Verification failed', RESUMABLE: 'Resume available',
  READY: 'Ready', DEFERRED: 'Deferred Cache', UNINDEXABLE: 'Unindexable', SOURCE_TOO_LARGE: 'Source Too Large',
};

const tones: Record<ScientificStatus, string> = {
  PENDING: 'text-status-unassigned', UNKNOWN: 'text-status-unassigned',
  RUNNING: 'text-status-running', PUBLISHING: 'text-status-running',
  SUCCEEDED: 'text-status-published', PUBLISHED: 'text-status-published', READY: 'text-status-published',
  CACHED: 'text-status-cached', FAILED: 'text-status-failed', ABORTED: 'text-status-failed',
  VERIFICATION_FAILED: 'text-status-failed', RESUMABLE: 'text-status-reconciling',
  UNINDEXABLE: 'text-status-failed', SOURCE_TOO_LARGE: 'text-status-failed',
  INTERRUPTED: 'text-status-reconciling', RECONCILING: 'text-status-reconciling', CANCELLED: 'text-status-reconciling',
  FILTERED: 'text-status-filtered', DEFERRED: 'text-status-filtered',
};

export function StatusGlyph({ status, className }: { status: ScientificStatus; className?: string }) {
  const common = { width: 12, height: 12, viewBox: '0 0 12 12', className: cn('inline-block shrink-0', className), 'aria-hidden': true } as const;
  if (['SUCCEEDED', 'PUBLISHED', 'READY'].includes(status)) return <svg {...common}><circle cx="6" cy="6" r="4" fill="currentColor" /></svg>;
  if (status === 'CACHED') return <svg {...common}><circle cx="6" cy="6" r="4" fill="none" stroke="currentColor" strokeWidth="1.5" /><circle cx="6" cy="6" r="1.5" fill="currentColor" /></svg>;
  if (['RUNNING', 'PUBLISHING'].includes(status)) return <svg {...common}><path d="M6 6 V2 A4 4 0 0 1 10 6 Z" fill="currentColor" /><circle cx="6" cy="6" r="4" fill="none" stroke="currentColor" strokeWidth="1.5" /></svg>;
  if (status === 'VERIFICATION_FAILED') return <TriangleAlert size={12} aria-hidden className={common.className} />;
  if (status === 'RESUMABLE') return <RotateCcw size={12} aria-hidden className={common.className} />;
  if (['FAILED', 'ABORTED', 'UNINDEXABLE', 'SOURCE_TOO_LARGE'].includes(status)) return <svg {...common}><path d="m3 3 6 6m0-6-6 6" stroke="currentColor" strokeWidth="1.8" /></svg>;
  if (['FILTERED', 'DEFERRED'].includes(status)) return <svg {...common}><path d="m6 1 5 5-5 5-5-5Z" fill="currentColor" /></svg>;
  if (['INTERRUPTED', 'RECONCILING', 'CANCELLED'].includes(status)) return <svg {...common}><rect x="2" y="2" width="8" height="8" fill="currentColor" /></svg>;
  return <svg {...common}><rect x="2.5" y="2.5" width="7" height="7" fill="none" stroke="currentColor" strokeWidth="1.5" /></svg>;
}

export function statusTone(status: ScientificStatus): string {
  return tones[status];
}

type RunStatus = { status: ScientificStatus; label: string };

const runStates: Record<RunRecord['state'], RunStatus> = {
  created: { status: 'PENDING', label: 'Run created' },
  validating: { status: 'RUNNING', label: 'Validating run' },
  planned: { status: 'READY', label: 'Run planned' },
  queued: { status: 'PENDING', label: 'Run queued' },
  running: { status: 'RUNNING', label: 'Computing' },
  cancelling: { status: 'RECONCILING', label: 'Run cancelling' },
  reconciling: { status: 'RECONCILING', label: 'Reconciling run' },
  verifying: { status: 'RUNNING', label: 'Verifying results' },
  verification_failed: { status: 'VERIFICATION_FAILED', label: labels.VERIFICATION_FAILED },
  publishing: { status: 'PUBLISHING', label: 'Publishing results' },
  retryable: { status: 'RESUMABLE', label: labels.RESUMABLE },
  succeeded: { status: 'PUBLISHED', label: 'Results published' },
  failed: { status: 'FAILED', label: 'Run failed' },
  cancelled: { status: 'CANCELLED', label: 'Run cancelled' },
};

export function runStatus(run: RunRecord): RunStatus {
  if (run.state === 'retryable' && !hasResumeTarget(run)) {
    return { status: 'PENDING', label: 'Resume unavailable' };
  }
  return runStates[run.state] ?? { status: 'UNKNOWN', label: labels.UNKNOWN };
}

export function RunStatusPill({ run, checking, showRevision }: {
  run: RunRecord; checking?: boolean; showRevision?: boolean;
}) {
  const { status, label } = runStatus(run);
  return (
    <>
      <StatusPill status={checking ? 'RUNNING' : status} label={label} />
      {showRevision && <span className="text-xs text-ink-muted">Revision {run.revision}</span>}
      {run.state === 'verification_failed' && (
        <span className="text-xs text-ink-muted">Results from this run were not published.</span>
      )}
    </>
  );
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
