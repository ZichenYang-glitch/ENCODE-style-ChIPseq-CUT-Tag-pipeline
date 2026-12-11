import { useEffect, useState } from 'react';
import { useNavigate } from 'react-router-dom';
import { ArrowRight, Search } from 'lucide-react';
import { Dialog, DialogContent, DialogTitle } from '../components/ui/dialog';

const destinations = [
  { label: 'Packs · Workflow Catalog & Launch', path: '/workflows', hint: 'Readiness & Pack contracts' },
  { label: 'Runs · Evidence & Handoff', path: '/runs', hint: 'Attempts, task matrix & immutable bundles' },
  { label: 'System · Environment & Account', path: '/system', hint: 'Doctor projection & Plan A policy' },
];

export function CommandPalette({
  open: controlledOpen,
  onOpenChange,
}: {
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
  const matches = destinations.filter((item) =>
    `${item.label} ${item.hint}`.toLowerCase().includes(query.toLowerCase()),
  );

  return (
    <Dialog open={open} onOpenChange={setOpen}>
      <DialogContent className="mt-20 self-start p-0" aria-describedby={undefined}>
        <DialogTitle className="sr-only">Command palette</DialogTitle>
        <div className="relative flex items-center border-b border-border-hairline px-3">
          <Search aria-hidden="true" size={15} className="shrink-0 text-ink-muted" />
          <input
            autoFocus
            className="w-full border-0 bg-transparent px-2.5 py-3 text-sm text-ink placeholder:text-ink-muted focus:outline-none"
            aria-label="Search destinations"
            placeholder="Go to Packs, Runs, or System…"
            value={query}
            onChange={(event) => setQuery(event.target.value)}
            onKeyDown={(event) => {
              if (event.key === 'Enter' && matches[0]) {
                event.preventDefault();
                go(matches[0].path);
              }
            }}
          />
        </div>
        <ul className="m-0 list-none space-y-0.5 p-2">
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
