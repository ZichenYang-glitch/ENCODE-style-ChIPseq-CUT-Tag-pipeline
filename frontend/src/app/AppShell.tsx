import { lazy, Suspense, useState } from 'react';
import { useQuery } from '@tanstack/react-query';
import { Activity, Dna, History, Moon, Settings, ShieldCheck, Sparkles, Sun } from 'lucide-react';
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
  const [paletteOpen, setPaletteOpen] = useState(false);
  const viewer = useQuery({ queryKey: ['viewer-config'], queryFn: () => getViewerConfig(), staleTime: 60_000 });
  const slots = viewer.data?.agent_slots ?? [];
  return (
    <div className="min-h-screen bg-canvas text-ink lg:grid lg:grid-cols-[12rem_minmax(0,1fr)]">
      <aside className="border-b border-border-hairline bg-surface p-3 lg:sticky lg:top-0 lg:flex lg:h-screen lg:flex-col lg:justify-between lg:border-b-0 lg:border-r">
        <div>
          <Link
            to="/workflows"
            className="mb-4 flex min-h-9 items-center gap-2 rounded-md px-2 text-base font-semibold tracking-tight text-accent transition-colors hover:bg-surface-inset"
          >
            <Dna aria-hidden="true" size={20} />
            <span>HelixWeave</span>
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
        </div>
        <div className="hidden rounded-md border border-border-hairline bg-surface-inset/60 p-2.5 text-[11px] leading-4 text-ink-muted lg:block">
          <div className="mb-1 flex items-center gap-1.5 font-medium text-ink">
            <ShieldCheck aria-hidden="true" size={13} className="text-accent" />
            <span>Local Control Plane</span>
          </div>
          <p className="m-0">Air-gap ready · Evidence over inference</p>
          <p className="mb-0 mt-1 font-mono text-[10px] uppercase tracking-wider text-ink-muted">
            {theme === 'lab-day' ? 'Lab Day' : 'Dark Room'}
          </p>
        </div>
      </aside>
      <div className="flex min-h-screen min-w-0 flex-col">
        <header className="sticky top-0 z-20 flex min-h-14 flex-wrap items-center justify-between gap-2 border-b border-border-hairline bg-surface/95 px-4 py-2 backdrop-blur-sm">
          <div className="min-w-0">
            <h1 className="m-0 truncate text-sm font-semibold tracking-tight text-ink">{routeTitle(pathname)}</h1>
            <p className="m-0 text-[11px] text-ink-muted">Precision Scientific Instrument · same-origin control plane</p>
          </div>
          <div className="flex items-center gap-1.5">
            <Button
              type="button"
              variant="secondary"
              size="sm"
              className="hidden font-mono text-[11px] text-ink-muted sm:inline-flex"
              onClick={() => setPaletteOpen(true)}
              aria-label="Open command palette (⌘K)"
            >
              ⌘K
            </Button>
            <Button
              type="button"
              variant="ghost"
              size="icon"
              onClick={() => setTheme(theme === 'lab-day' ? 'dark-room' : 'lab-day')}
              aria-label={`Switch to ${theme === 'lab-day' ? 'Dark Room' : 'Lab Day'}`}
              title={`Switch to ${theme === 'lab-day' ? 'Dark Room' : 'Lab Day'}`}
            >
              {theme === 'lab-day' ? <Moon aria-hidden="true" size={16} /> : <Sun aria-hidden="true" size={16} />}
            </Button>
            {slots.length > 0 && (
              <Button
                type="button"
                variant={open ? 'primary' : 'secondary'}
                size="sm"
                onClick={() => setOpen(!open)}
                aria-expanded={open}
              >
                <Sparkles aria-hidden="true" size={14} /> Agent
              </Button>
            )}
            <span className="hidden rounded border border-border-hairline bg-surface-inset px-2 py-0.5 font-mono text-[11px] text-ink-muted md:inline">
              {principal?.username}
            </span>
            <Button type="button" variant="ghost" size="sm" onClick={() => void logout()}>Sign out</Button>
          </div>
        </header>
        <div className="flex min-h-0 min-w-0 flex-1">
          <main className="min-w-0 flex-1 p-3 lg:p-4">
            <Outlet />
          </main>
          {open && slots.length > 0 && (
            <Suspense
              fallback={
                <aside
                  className="fixed bottom-0 right-0 top-14 z-30 w-96 border-l border-border-strong bg-surface p-4 xl:sticky xl:top-14 xl:h-[calc(100vh-3.5rem)] xl:shrink-0"
                  role="status"
                >
                  <div className="space-y-3">
                    <div className="skeleton-bar w-40" />
                    <div className="skeleton-bar h-20 w-full" />
                    <p className="m-0 text-xs text-ink-muted">Loading AgentDock…</p>
                  </div>
                </aside>
              }
            >
              <AgentDock slots={slots} grant={grant} onClose={() => setOpen(false)} />
            </Suspense>
          )}
        </div>
      </div>
      <CommandPalette open={paletteOpen} onOpenChange={setPaletteOpen} />
    </div>
  );
}
