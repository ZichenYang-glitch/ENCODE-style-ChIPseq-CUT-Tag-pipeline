import { useEffect, useState } from 'react';
import { useNavigate } from 'react-router-dom';
import { packEntry } from '../features/packs/PackStatus';
import type { RunRecord, WorkflowListItem } from '../api/generated/models';
import { ArrowRight, Search } from 'lucide-react';
import { runStatus } from '../components/scientific/StatusPill';
import { Dialog, DialogContent, DialogTitle } from '../components/ui/dialog';

const destinations = [
  { label: 'Workflows', path: '/workflows', hint: 'Choose a workflow or resume a draft' },
  { label: 'Runs', path: '/runs', hint: 'Check tasks, logs and results' },
  { label: 'System', path: '/system', hint: 'Site settings, resources and account' },
];

export function CommandPalette({
  workflows = [], recent = [], runs = recent, hasMore = false,
  open: controlledOpen,
  onOpenChange,
}: {
  workflows?: WorkflowListItem[];
  recent?: RunRecord[];
  runs?: RunRecord[];
  hasMore?: boolean;
  open?: boolean;
  onOpenChange?: (open: boolean) => void;
} = {}) {
  const [internalOpen, setInternalOpen] = useState(false);
  const open = controlledOpen ?? internalOpen;
  const setOpen = (next: boolean) => {
    setInternalOpen(next);
    onOpenChange?.(next);
  };
  const [query, setQuery] = useState('');
  const navigate = useNavigate();

  useEffect(() => {
    const listener = (event: KeyboardEvent) => {
      if (event.isComposing) return;
      if ((event.metaKey || event.ctrlKey) && event.key.toLowerCase() === 'k') {
        event.preventDefault();
        setOpen(!open);
      }
    };
    window.addEventListener('keydown', listener);
    return () => window.removeEventListener('keydown', listener);
  }, [open]);

  const go = (path: string) => {
    setOpen(false);
    setQuery('');
    void navigate(path);
  };
  const needle = query.toLowerCase();
  const matches = [
    ...destinations,
    ...workflows.map(pack => {
      const entry = packEntry(pack);
      return { label: pack.name, hint: `${pack.workflow_id} · v${pack.version} · ${entry.status}`, path: entry.details };
    }),
    ...(open && query ? runs : recent).map(run => ({
      label: `${run.workflow_id} · ${runStatus(run).label}`, hint: run.run_id,
      alias: `${run.workflow_id} · ${run.state}`,
      path: `/runs/${encodeURIComponent(run.run_id)}?view=${run.state === 'succeeded' ? 'handoff' : 'evidence'}`,
    })),
  ].filter((item) =>
    `${item.label} ${item.hint}`.toLowerCase().includes(needle) ||
    ('alias' in item && `${item.alias} ${item.hint}`.toLowerCase().includes(needle)),
  );

  return (
    <Dialog open={open} onOpenChange={setOpen}>
      <DialogContent className="mt-20 self-start p-0" aria-describedby={undefined}>
        <DialogTitle className="sr-only">Command palette</DialogTitle>
        <div className="relative flex items-center border-b border-border-hairline px-3">
          <Search aria-hidden="true" size={15} className="shrink-0 text-ink-muted" />
          <input
            autoFocus
            className="w-full border-0 bg-transparent py-3 pr-9 pl-2.5 text-sm text-ink placeholder:text-ink-muted focus:outline-none"
            aria-label="Search destinations"
            placeholder="Find a workflow, run or page…"
            value={query}
            onChange={(event) => setQuery(event.target.value)}
            onKeyDown={(event) => {
              if (event.nativeEvent.isComposing) return;
              if (event.key === 'Enter' && matches[0]) {
                event.preventDefault();
                go(matches[0].path);
              }
            }}
          />
        </div>
        {hasMore && (
          <p className="px-3 pt-2 text-xs text-ink-muted">
            Search includes only loaded runs.{' '}
            <button type="button" className="text-accent underline" onClick={() => go('/runs')}>Open Runs</button> to load more.
          </p>
        )}
        <ul className="m-0 max-h-[60dvh] list-none space-y-0.5 overflow-y-auto p-2 [overflow-wrap:anywhere]">
          {matches.map((item) => (
            <li key={item.path}>
              <button
                type="button"
                className="flex w-full items-center justify-between gap-2 rounded-md px-3 py-2 text-left transition-colors hover:bg-surface-selected focus:bg-surface-selected"
                onClick={() => go(item.path)}
              >
                <span>
                  <span className="block text-sm font-medium text-ink">{item.label}</span>
                  <span className="block text-xs text-ink-muted">{item.hint}</span>
                </span>
                <ArrowRight aria-hidden="true" size={14} className="shrink-0 text-ink-muted" />
              </button>
            </li>
          ))}
          {matches.length === 0 && (
            <li className="p-4 text-center text-sm text-ink-muted">No matching destination.</li>
          )}
        </ul>
      </DialogContent>
    </Dialog>
  );
}
