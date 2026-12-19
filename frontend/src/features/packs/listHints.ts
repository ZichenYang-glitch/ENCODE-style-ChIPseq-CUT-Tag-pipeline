import type { WorkflowListItem } from '../../api/generated/models';

// Keep the hint stable across searches by grouping before filtering.
export function duplicateHints(rows: { id: string; label: string }[]) {
  const groups = new Map<string, string[]>();
  for (const { id, label } of rows) {
    const group = groups.get(label);
    if (group) group.push(id);
    else groups.set(label, [id]);
  }

  const hints = new Map<string, string>();
  for (const ids of groups.values()) {
    if (ids.length < 2) continue;
    const tails = ids.map(id => id.length > 6 ? '…' + id.slice(-6) : id);
    const unique = new Set(tails).size === ids.length;
    ids.forEach((id, i) => hints.set(id, unique ? tails[i] : '#' + (i + 1)));
  }
  return hints;
}

export function workflowHints(workflows: WorkflowListItem[]) {
  return duplicateHints(workflows.map(({ workflow_id, name, version }) => ({
    id: workflow_id, label: JSON.stringify([name, version]),
  })));
}
