import { lazy, Suspense, useMemo, useState } from 'react';
import { useQuery } from '@tanstack/react-query';
import { Moon, Search, Settings, Sparkles, Sun } from 'lucide-react';
import { Link, NavLink, Outlet, useLocation } from 'react-router-dom';
import { getViewerConfig } from '../api/generated/viewer/viewer';
import { listWorkflows } from '../api/generated/workflows/workflows';
import { Button } from '../components/ui/button';
import { useRunInventory } from '../routes/runs/useRunInventory';
import { AgentProvider, useAgentContext } from './agent-context';
import { CommandPalette } from './CommandPalette';
import { useTheme } from './theme';

const AgentDock = lazy(() => import('../features/agent-dock/AgentDock'));

function Workspace() {
  const { theme, setTheme } = useTheme();
  const { open, setOpen, grant } = useAgentContext();
  const [palette, setPalette] = useState(false);
  const viewer = useQuery({ queryKey: ['viewer-config'], queryFn: () => getViewerConfig(), staleTime: 60_000 });
  const slots = (viewer.data?.agent_slots ?? []).filter(slot => {
    if (!grant) return true;
    if (grant.kind === 'draft') return slot.capabilities.intake_patch;
    return grant.kind === 'bundle' ? slot.capabilities.handoff_guide : slot.capabilities.evidence_explain;
  });
  const catalog = useQuery({ queryKey: ['workflows'], queryFn: () => listWorkflows() });
  const inventory = useRunInventory();
  const workflows = catalog.isSuccess ? catalog.data.workflows : [];
  const byUpdated = useMemo(() =>
    inventory.runs.slice().sort((a, b) => Date.parse(b.updated_at) - Date.parse(a.updated_at)), [inventory.runs]);
  const scope = grant?.kind === 'draft' ? [grant.kind, grant.draft_id, grant.contract_sha256] :
    grant && [grant.kind, grant.run_id, grant.attempt_id, grant.task_key, grant.generation_id, grant.manifest_sha256];
  const themeLabel = theme === 'lab-day' ? 'Switch to Dark Room' : 'Switch to Lab Day';

  return (
    <>
      <header className="work-header">
        <Link className="brand" to="/runs" aria-label="HelixWeave">
          <svg width="28" height="28" viewBox="0 0 32 32" aria-hidden="true" fill="none" strokeLinecap="round" strokeWidth="4.3">
            <path stroke="var(--hw-border-strong)" d="M4 20C9 20 12 24 17 24C25 24 25 11 29 8M3 24C7 21 7 8 15 8C20 8 23 12 28 12" />
            <path stroke="currentColor" d="M4 15C10 15 12 3 19 3M13 29C20 29 22 17 28 17M4 26C12 26 18 6 28 6" />
          </svg>
          <span className="max-sm:hidden">HelixWeave</span>
        </Link>
        <nav className="flex h-full flex-1 gap-4 sm:gap-8" aria-label="Workspace">
          <NavLink to="/runs">Runs</NavLink>
          <NavLink to="/workflows">Workflows</NavLink>
        </nav>
        <Button variant="ghost" size="icon" aria-label="Search workspace" title="Search workspace (Ctrl / ⌘ K)" onClick={() => setPalette(true)}>
          <Search size={17} aria-hidden />
        </Button>
        <Button variant="ghost" size="icon" aria-label={themeLabel} title={themeLabel}
          onClick={() => setTheme(theme === 'lab-day' ? 'dark-room' : 'lab-day')}>
          {theme === 'lab-day' ? <Moon size={17} /> : <Sun size={17} />}
        </Button>
        {slots.length > 0 && <Button variant={open ? 'secondary' : 'ghost'} size="sm" className="max-[450px]:size-8 max-[450px]:p-0" aria-expanded={open}
          aria-label="Agent" title="Agent" onClick={() => setOpen(!open)}>
          <Sparkles aria-hidden size={16} /><span className="max-[450px]:sr-only">Agent</span>
        </Button>}
        <NavLink to="/system" title="Site settings and resources" aria-label="Site settings and resources"
          className="grid size-8 shrink-0 place-items-center rounded-lg text-ink-muted hover:bg-surface-inset aria-[current=page]:bg-surface-selected aria-[current=page]:text-ink">
          <Settings aria-hidden size={18} />
        </NavLink>
      </header>
      <div className="work-body">
        <main className="min-w-0 flex-1"><div className="work-page"><Outlet context={{ ...inventory, workflows, catalogPending: catalog.isPending, catalogError: catalog.isError }} /></div></main>
        {open && slots.length > 0 && (
          <Suspense fallback={<div role="status" className="p-3 text-ink-muted">Opening agent…</div>}>
            <AgentDock key={JSON.stringify([scope, slots.map(slot => slot.slot_id)])} slots={slots} grant={grant} onClose={() => setOpen(false)} />
          </Suspense>
        )}
      </div>
      <CommandPalette workflows={workflows} recent={byUpdated.slice(0, 6)} hasMore={inventory.hasMore} runs={byUpdated} open={palette} onOpenChange={setPalette} />
    </>
  );
}

export function AppShell() {
  const { pathname } = useLocation();
  return (
    <div className="work-shell">
      {/* A route owns its grant and stream. Never render a prior workflow's draft on a new route. */}
      <AgentProvider key={pathname}>
        <Workspace />
      </AgentProvider>
    </div>
  );
}
