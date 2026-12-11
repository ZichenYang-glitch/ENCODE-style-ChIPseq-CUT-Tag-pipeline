import { useEffect, useState } from 'react';
import { useNavigate } from 'react-router-dom';
import { Dialog, DialogContent, DialogTitle } from '../components/ui/dialog';

const destinations = [
  { label: 'Packs · Workflow Catalog & Launch', path: '/workflows' },
  { label: 'Runs · Evidence & Handoff', path: '/runs' },
  { label: 'System · Environment & Account', path: '/system' },
];

export function CommandPalette() {
  const [open, setOpen] = useState(false);
  const [query, setQuery] = useState('');
  const navigate = useNavigate();
  useEffect(() => {
    const listener = (event: KeyboardEvent) => {
      if ((event.metaKey || event.ctrlKey) && event.key.toLowerCase() === 'k') {
        event.preventDefault();
        setOpen((value) => !value);
      }
    };
    window.addEventListener('keydown', listener);
    return () => window.removeEventListener('keydown', listener);
  }, []);
  const go = (path: string) => { setOpen(false); void navigate(path); };
  const matches = destinations.filter((item) => item.label.toLowerCase().includes(query.toLowerCase()));
  return <Dialog open={open} onOpenChange={setOpen}><DialogContent className="self-start mt-20 p-0" aria-describedby={undefined}><DialogTitle className="sr-only">Command palette</DialogTitle><div><input autoFocus className="w-full rounded-t-md border-b border-border-hairline bg-surface p-3 text-ink" aria-label="Search destinations" placeholder="Go to Packs, Runs, or System…" value={query} onChange={(event) => setQuery(event.target.value)} /><ul className="m-0 list-none p-2">{matches.map((item) => <li key={item.path}><button className="w-full rounded-md p-2 text-left hover:bg-surface-selected focus:bg-surface-selected" onClick={() => go(item.path)}>{item.label}</button></li>)}{matches.length === 0 && <li className="p-3 text-sm text-ink-muted">No matching destination.</li>}</ul></div></DialogContent></Dialog>;
}
