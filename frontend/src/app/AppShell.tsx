import { lazy, Suspense } from 'react';
import { useQuery } from '@tanstack/react-query';
import { Activity, Dna, History, Moon, Settings, Sparkles, Sun } from 'lucide-react';
import { Link, Outlet, useLocation } from 'react-router-dom';
import { getViewerConfig } from '../api/generated/viewer/viewer';
import { Button } from '../components/ui/button';
import { useAgentContext } from './agent-context';
import { useAuth } from './auth';
import { CommandPalette } from './CommandPalette';
import { useTheme } from './theme';

const AgentDock = lazy(() => import('../features/agent-dock/AgentDock'));

function routeTitle(pathname: string): string {
  if (pathname.endsWith('/new-run')) return 'Run Authoring · Config / Samples / Review';
  if (pathname.startsWith('/workflows/')) return 'Workflow Pack · Contract & Launch';
  if (pathname === '/workflows') return 'Workflow Catalog & Launch';
  if (pathname.startsWith('/runs/')) return 'Run Console · Evidence / Bundle Handoff';
  if (pathname === '/runs') return 'Run Inventory';
  return 'System · Environment & Account';
}

export function AppShell() {
  const { pathname } = useLocation();
  const { theme, setTheme } = useTheme();
  const { principal, logout } = useAuth();
  const { open, setOpen, grant } = useAgentContext();
  const viewer = useQuery({ queryKey: ['viewer-config'], queryFn: () => getViewerConfig(), staleTime: 60_000 });
  const slots = viewer.data?.agent_slots ?? [];
  return (
    <div className="min-h-screen bg-canvas text-ink lg:grid lg:grid-cols-[11rem_minmax(0,1fr)]">
      <aside className="border-b border-border-hairline bg-surface p-3 lg:min-h-screen lg:border-b-0 lg:border-r">
        <Link to="/workflows" className="mb-4 flex min-h-9 items-center gap-2 px-2 text-base font-semibold text-accent">
          <Dna aria-hidden="true" size={20} /> HelixWeave
        </Link>
        <nav aria-label="Primary" className="flex gap-1 lg:flex-col">
          <Link className="nav-link" aria-current={pathname.startsWith('/workflows') ? 'page' : undefined} to="/workflows">
            <Activity aria-hidden="true" size={16} /> Packs
          </Link>
          <Link className="nav-link" aria-current={pathname.startsWith('/runs') ? 'page' : undefined} to="/runs">
            <History aria-hidden="true" size={16} /> Runs
          </Link>
          <Link className="nav-link" aria-current={pathname === '/system' ? 'page' : undefined} to="/system">
            <Settings aria-hidden="true" size={16} /> System
          </Link>
        </nav>
        <p className="mt-5 hidden px-3 text-[11px] leading-4 text-ink-muted lg:block">Local-first<br />Air-gap ready<br />Evidence over inference</p>
      </aside>
      <div className="flex min-w-0 flex-col">
        <header className="flex min-h-14 flex-wrap items-center justify-between gap-2 border-b border-border-hairline bg-surface px-3 py-2">
          <div className="min-w-0">
            <h1 className="m-0 truncate text-sm font-semibold">{routeTitle(pathname)}</h1>
            <p className="m-0 text-[11px] text-ink-muted">Precision Scientific Instrument · same-origin control plane</p>
          </div>
          <div className="flex items-center gap-1">
            <kbd className="hidden rounded-md border border-border-hairline px-2 py-1 font-mono text-[11px] text-ink-muted sm:block">⌘K</kbd>
            <Button variant="ghost" size="icon" onClick={() => setTheme(theme === 'lab-day' ? 'dark-room' : 'lab-day')} aria-label={`Switch to ${theme === 'lab-day' ? 'Dark Room' : 'Lab Day'}`}>
              {theme === 'lab-day' ? <Moon aria-hidden="true" size={16} /> : <Sun aria-hidden="true" size={16} />}
            </Button>
            {slots.length > 0 && (
              <Button variant={open ? 'primary' : 'secondary'} size="sm" onClick={() => setOpen(!open)} aria-expanded={open}>
                <Sparkles aria-hidden="true" size={14} /> Agent
              </Button>
            )}
            <span className="hidden px-2 text-xs text-ink-muted md:inline">{principal?.username}</span>
            <Button variant="ghost" size="sm" onClick={() => void logout()}>Sign out</Button>
          </div>
        </header>
        <main className="min-w-0 flex-1 p-2 sm:p-3 lg:p-4">
          <Outlet />
        </main>
      </div>
      <CommandPalette />
      {open && slots.length > 0 && (
        <Suspense fallback={<aside className="fixed bottom-0 right-0 top-0 z-30 w-96 border-l border-border-strong bg-surface p-4" role="status">Loading AgentDock…</aside>}>
          <AgentDock slots={slots} grant={grant} onClose={() => setOpen(false)} />
        </Suspense>
      )}
    </div>
  );
}
