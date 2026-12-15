import { lazy, Suspense, useEffect, useState } from 'react';
import { useQuery } from '@tanstack/react-query';
import { CircleAlert, Eye, History, Layers, LogOut, Menu, Moon, PanelLeft, Search, Settings, Sparkles, Sun, Workflow } from 'lucide-react';
import { Link, Outlet, useLocation, useMatch } from 'react-router-dom';
import { getViewerConfig } from '../api/generated/viewer/viewer';
import { packEntry } from '../features/packs/PackStatus';
import type { RunRecord, WorkflowListItem } from '../api/generated/models';
import { listRuns } from '../api/generated/runs/runs';
import { listWorkflows } from '../api/generated/workflows/workflows';
import { runStateToStatus, StatusGlyph, statusTone } from '../components/scientific/StatusPill';
import { Button } from '../components/ui/button';
import { Dialog, DialogContent, DialogTitle } from '../components/ui/dialog';
import { AgentProvider, useAgentContext } from './agent-context';
import { useAuth } from './auth';
import { CommandPalette } from './CommandPalette';
import { useTheme } from './theme';

const AgentDock = lazy(() => import('../features/agent-dock/AgentDock'));

interface Inventory {
  workflows: (WorkflowListItem & { label: string })[];
  recent: RunRecord[];
}

function Navigation({ workflows, recent, onNavigate }: Inventory & { onNavigate?: () => void }) {
  const { principal, logout } = useAuth();
  const { pathname } = useLocation();
  const selected = useMatch('/workflows/:workflowId/*')?.params.workflowId;

  return (
    <div className="rail-inner">
      <Link className="brand" to="/workflows" aria-label="HelixWeave" onClick={onNavigate}>
        <svg width="28" height="28" viewBox="0 0 32 32" aria-hidden="true" fill="none" strokeLinecap="round" strokeWidth="4.3">
          <path stroke="var(--hw-border-strong)" d="M4 20C9 20 12 24 17 24C25 24 25 11 29 8M3 24C7 21 7 8 15 8C20 8 23 12 28 12" />
          <path stroke="currentColor" d="M4 15C10 15 12 3 19 3M13 29C20 29 22 17 28 17M4 26C12 26 18 6 28 6" />
        </svg>
        <span>HelixWeave</span>
      </Link>
      <nav className="min-h-0 flex-1 overflow-y-auto" aria-label="Workspace">
        <Link className="nav-link" title="Packs" aria-label="Packs" to="/workflows" aria-current={pathname === '/workflows' ? 'page' : undefined} onClick={onNavigate}>
          <Layers size={17} aria-hidden /><span>Packs</span>
        </Link>
        <Link className="nav-link" title="Runs" aria-label="Runs" to="/runs" aria-current={pathname === '/runs' ? 'page' : undefined} onClick={onNavigate}>
          <History size={17} aria-hidden /><span>Runs</span>
        </Link>
        {workflows.length ? <h2>Workflows</h2> : null}
        {workflows.map(pack => {
          const entry = packEntry(pack);
          const Icon = entry.readOnly ? Eye : entry.canRun ? Workflow : CircleAlert;
          const label = `${pack.label} · ${entry.navigationHint}`;
          const sameName = pack.label !== pack.name;
          return (
            <Link key={pack.workflow_id} className="nav-link" title={label} aria-label={label}
              aria-current={selected === pack.workflow_id ? 'page' : undefined} onClick={onNavigate} to={entry.href}>
              <Icon size={16} aria-hidden />
              <span className="min-w-0">
                <span className="flex items-baseline gap-1.5">
                  <span className="truncate">{pack.name}</span>
                  {sameName && <code className="max-w-1/2 shrink-0 truncate text-xs font-normal text-ink-muted">v{pack.version}</code>}
                </span>
                <span className="flex gap-1.5 text-xs font-normal text-ink-muted">
                  <span className="shrink-0">{entry.status}</span>
                  {sameName && <code className="truncate">{pack.workflow_id}</code>}
                </span>
              </span>
            </Link>
          );
        })}
        {recent.length ? <h2>Recent runs</h2> : null}
        {recent.map(run => {
          const path = `/runs/${encodeURIComponent(run.run_id)}`;
          const label = `${run.workflow_id} · ${run.run_id} · ${run.state}`;
          const status = runStateToStatus(run.state);
          return (
            <Link key={run.run_id} className="nav-link" aria-current={pathname === path ? 'page' : undefined}
              aria-label={label} title={label} to={path + '?view=evidence'} onClick={onNavigate}>
              <StatusGlyph status={status} className={`size-4 ${statusTone(status)}`} />
              <span className="min-w-0">
                <span className="block truncate">{run.workflow_id}</span>
                <span className="mt-0.5 block truncate text-[11px] font-normal text-ink-muted">
                  {run.state} · <code>{run.run_id.length > 11 ? '…' + run.run_id.slice(-9) : run.run_id}</code>
                </span>
              </span>
            </Link>
          );
        })}
      </nav>
      <Link className="nav-link" to="/system" aria-label="System" title="System" aria-current={pathname === '/system' ? 'page' : undefined} onClick={onNavigate}>
        <Settings aria-hidden size={17} /><span>System</span>
      </Link>
      <div className="rail-account">
        <span className="truncate" title={principal?.username}>{principal?.username}</span>
        <Button size="icon" variant="ghost" title="Sign out" aria-label="Sign out" onClick={() => void logout()}><LogOut size={16} /></Button>
      </div>
    </div>
  );
}

function Workspace({ toggleRail, compact }: { toggleRail: () => void; compact: boolean }) {
  const { pathname } = useLocation();
  const { theme, setTheme } = useTheme();
  const { open, setOpen, grant } = useAgentContext();
  const [palette, setPalette] = useState(false);
  const [menu, setMenu] = useState(false);
  const viewer = useQuery({ queryKey: ['viewer-config'], queryFn: () => getViewerConfig(), staleTime: 60_000 });
  const slots = (viewer.data?.agent_slots ?? []).filter(slot => {
    if (!grant) return true;
    if (grant.kind === 'draft') return slot.capabilities.intake_patch;
    return grant.kind === 'bundle' ? slot.capabilities.handoff_guide : slot.capabilities.evidence_explain;
  });
  const selected = useMatch('/workflows/:workflowId/*')?.params.workflowId;
  const catalog = useQuery({ queryKey: ['workflows'], queryFn: () => listWorkflows() });
  const runs = useQuery({ queryKey: ['runs'], queryFn: () => listRuns(), refetchOnMount: 'always',
    refetchInterval: (query) => query.state.data?.runs.some(r => r.active_attempt_id) ? 15_000 : false,
  });
  const workflows = catalog.data?.workflows ?? [];
  const recent = runs.data?.runs.slice().sort((a, b) => Date.parse(b.updated_at) - Date.parse(a.updated_at)).slice(0, 6) ?? [];
  const currentRun = useMatch('/runs/:runId')?.params.runId;
  const packId = selected ?? runs.data?.runs.find(run => run.run_id === currentRun)?.workflow_id;
  const counts = new Map<string, number>();
  for (const { name } of workflows) counts.set(name, (counts.get(name) ?? 0) + 1);
  const navigation = workflows.map(pack => ({
    ...pack, label: counts.get(pack.name) === 1 ? pack.name : `${pack.workflow_id} · ${pack.name}`,
  }));
  const workflow = navigation.find(item => item.workflow_id === packId);
  const label = workflow?.label ?? packId ?? (pathname === '/workflows' ? 'Packs' : pathname.startsWith('/runs') ? 'Runs' : 'System');
  const scope = grant?.kind === 'draft' ? [grant.kind, grant.draft_id, grant.contract_sha256] :
    grant && [grant.kind, grant.run_id, grant.attempt_id, grant.task_key, grant.generation_id, grant.manifest_sha256];
  const themeLabel = theme === 'lab-day' ? 'Switch to Dark Room' : 'Switch to Lab Day';

  useEffect(() => {
    const desktop = window.matchMedia('(min-width: 800px)');
    const dismiss = () => setMenu(false);
    desktop.addEventListener('change', dismiss);
    return () => desktop.removeEventListener('change', dismiss);
  }, []);

  return (
    <>
      <aside className="work-rail" id="rail"><Navigation workflows={navigation} recent={recent} /></aside>
      <header className="work-header">
        <Button variant="ghost" size="icon" className="max-[799px]:hidden" aria-label={compact ? 'Expand sidebar' : 'Collapse sidebar'}
          aria-controls="rail" aria-expanded={!compact} onClick={toggleRail}><PanelLeft size={17} /></Button>
        <Button variant="ghost" size="icon" className="min-[800px]:hidden" aria-label="Open navigation" onClick={() => setMenu(true)}><Menu size={18} /></Button>
        <span className="mx-1 text-ink-muted max-sm:hidden">Workspace</span><span className="text-ink-muted max-sm:hidden">/</span>
        <span className="min-w-0 flex-1 truncate font-medium" title={label}>{label}</span>
        <Button variant="ghost" size="icon" aria-label="Search workspace" title="Search workspace (Ctrl / ⌘ K)" onClick={() => setPalette(true)}>
          <Search size={17} aria-hidden />
        </Button>
        <Button variant="ghost" size="icon" aria-label={themeLabel} title={themeLabel}
          onClick={() => setTheme(theme === 'lab-day' ? 'dark-room' : 'lab-day')}>
          {theme === 'lab-day' ? <Moon size={17} /> : <Sun size={17} />}
        </Button>
        {slots.length > 0 && <Button variant={open ? 'secondary' : 'ghost'} size="sm" aria-expanded={open}
          aria-label="Agent" title="Agent" onClick={() => setOpen(!open)}>
          <Sparkles aria-hidden size={16} /><span className="max-[450px]:sr-only">Agent</span>
        </Button>}
      </header>
      <div className="work-body">
        <main className="min-w-0 flex-1"><div className="work-page"><Outlet /></div></main>
        {open && slots.length > 0 && (
          <Suspense fallback={<div role="status" className="p-3 text-ink-muted">Opening agent…</div>}>
            <AgentDock key={JSON.stringify([scope, slots.map(slot => slot.slot_id)])} slots={slots} grant={grant} onClose={() => setOpen(false)} />
          </Suspense>
        )}
      </div>
      <Dialog open={menu} onOpenChange={setMenu}>
        <DialogContent className="h-dvh max-h-dvh w-64 justify-self-start rounded-none bg-canvas p-0">
          <DialogTitle className="sr-only">Workspace navigation</DialogTitle>
          <Navigation workflows={navigation} recent={recent} onNavigate={() => setMenu(false)} />
        </DialogContent>
      </Dialog>
      <CommandPalette workflows={workflows} recent={recent} open={palette} onOpenChange={setPalette} />
    </>
  );
}

export function AppShell() {
  const { pathname } = useLocation();
  const [compact, setCompact] = useState(false);
  return (
    <div className="work-shell" data-compact={compact}>
      {/* A route owns its grant and stream. Never render a prior workflow's draft on a new route. */}
      <AgentProvider key={pathname}>
        <Workspace compact={compact} toggleRail={() => setCompact(value => !value)} />
      </AgentProvider>
    </div>
  );
}
