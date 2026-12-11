import { Crosshair } from 'lucide-react';
import type { Issue } from '../../api/generated/models';
import { Button } from '../ui/button';
import { StatusGlyph, statusTone } from './StatusPill';

export function IssueLink({ issue, onFocus }: { issue: Issue; onFocus: (path: string) => void }) {
  const status = issue.severity === 'error' ? 'FAILED' : 'FILTERED';
  return (
    <li className="flex items-start gap-2.5 py-2 text-xs">
      <StatusGlyph status={status} className={`mt-0.5 ${statusTone(status)}`} />
      <div className="min-w-0 flex-1 space-y-0.5">
        <p className="m-0 font-medium text-ink">{issue.message}</p>
        <p className="m-0 flex flex-wrap items-center gap-1.5 font-mono text-[11px] text-ink-muted">
          <span className={statusTone(status)}>{issue.code}</span>
          {issue.path && (
            <>
              <span aria-hidden="true">·</span>
              <code className="metric-chip">{issue.path}</code>
            </>
          )}
          {issue.hint && (
            <>
              <span aria-hidden="true">·</span>
              <span className="font-sans text-ink-muted">{issue.hint}</span>
            </>
          )}
        </p>
      </div>
      {issue.path && (
        <Button size="sm" variant="secondary" onClick={() => onFocus(issue.path as string)} aria-label={`Focus ${issue.path}`}>
          <Crosshair aria-hidden="true" size={13} /> Focus
        </Button>
      )}
    </li>
  );
}
