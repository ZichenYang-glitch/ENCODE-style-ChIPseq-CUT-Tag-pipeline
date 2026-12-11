import { Crosshair } from 'lucide-react';
import type { Issue } from '../../api/generated/models';
import { Button } from '../ui/button';

export function IssueLink({ issue, onFocus }: { issue: Issue; onFocus: (path: string) => void }) {
  return (
    <li className="flex items-start gap-2 py-1.5 text-xs">
      <span className={issue.severity === 'error' ? 'text-status-failed' : 'text-status-filtered'} aria-hidden="true">
        {issue.severity === 'error' ? '✕' : '◆'}
      </span>
      <div className="min-w-0 flex-1">
        <p className="m-0 text-ink">{issue.message}</p>
        <p className="m-0 font-mono text-ink-muted">{issue.code}{issue.path ? ` · ${issue.path}` : ''}</p>
      </div>
      {issue.path && (
        <Button size="sm" variant="ghost" onClick={() => onFocus(issue.path as string)} aria-label={`Focus ${issue.path}`}>
          <Crosshair aria-hidden="true" size={13} /> Focus
        </Button>
      )}
    </li>
  );
}
