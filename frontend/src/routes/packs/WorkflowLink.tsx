import { workflowHints } from '../../features/packs/listHints';
import { Activity, ChevronRight } from 'lucide-react';
import { NavLink } from 'react-router-dom';
import type { WorkflowListItem } from '../../api/generated/models';
import { packEntry } from '../../features/packs/PackStatus';

// This is a catalog link. Only an explicit draft action goes to /new-run.
export function WorkflowLinks({ workflows, limit }: { workflows: WorkflowListItem[]; limit?: number }) {
  const hints = workflowHints(workflows);
  return workflows.slice(0, limit).map(workflow =>
    <WorkflowLink key={workflow.workflow_id} workflow={workflow} hint={hints.get(workflow.workflow_id)} />);
}

function WorkflowLink({ workflow, hint }: { workflow: WorkflowListItem; hint?: string }) {
  const entry = packEntry(workflow);
  return (
    <NavLink to={entry.details} end className="flex items-center gap-3 rounded-xl px-3 py-4 hover:bg-surface-inset aria-[current=page]:bg-surface-selected">
      <Activity aria-hidden className="shrink-0 text-status-running" size={21} strokeWidth={1.6} />
      <span className="min-w-0 flex-1">
        <strong className="block font-semibold">{workflow.name}</strong>
        <span className="text-xs text-ink-muted">
          {entry.navigationHint}{hint && ' · ' + hint}{entry.canRun && workflow.draft && ' · Draft'}
        </span>
      </span>
      <ChevronRight aria-hidden size={15} className="shrink-0 text-ink-muted" />
    </NavLink>
  );
}
