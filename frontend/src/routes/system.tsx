import { WorkflowLink } from './packs/WorkflowLink';
import { LogOut } from 'lucide-react';
import { Button } from '../components/ui/button';
import { useQuery } from '@tanstack/react-query';
import { listWorkflows } from '../api/generated/workflows/workflows';
import { MembersPanel } from '../features/members/MembersPanel';
import { EnvironmentStrip } from '../features/packs/EnvironmentStrip';
import { Panel, PanelHeader } from '../components/ui/panel';
import { useAuth } from '../app/auth';

export function SystemPage() {
  const query = useQuery({ queryKey: ['workflows'], queryFn: () => listWorkflows() });
  const { principal, logout } = useAuth();
  return (
    <div className="mx-auto max-w-5xl space-y-6">
      <header className="flex flex-wrap items-center justify-between gap-2">
        <h1>Site settings</h1>
        <Button variant="secondary" onClick={() => void logout()}><LogOut size={15} aria-hidden /> Sign out</Button>
      </header>
      <h2 className="text-base font-semibold">Environment and resources</h2>
      {query.isError ? <p role="alert" className="notice notice-error">Environment unavailable.</p> : query.data ? (
        <div className="space-y-4">
          <EnvironmentStrip environment={query.data.environment} />
          {query.data.workflows.length > 0 && (
            <details>
              <summary>Reference resources by workflow</summary>
              <p className="my-2 text-[13px] text-ink-muted">Choose a workflow and open Compatible references to check available revisions.</p>
              <div className="grid sm:grid-cols-2 lg:grid-cols-3">
                {query.data.workflows.map(workflow => <WorkflowLink key={workflow.workflow_id} workflow={workflow} />)}
              </div>
            </details>
          )}
        </div>
      ) : (
        <div className="panel space-y-2 p-3" role="status">
          <div className="skeleton-bar w-48" />
          <p className="m-0 text-xs text-ink-muted">Checking environment…</p>
        </div>
      )}
      {principal?.role === 'admin' && <MembersPanel key={principal.user_id} adminId={principal.user_id} />}
      <Panel>
        <PanelHeader title="Account and site policies" />
        <dl className="m-0 grid gap-3 p-4 text-sm sm:grid-cols-2">
          <div className="rounded-md border border-border-hairline bg-surface-inset/35 p-3">
            <dt className="text-xs font-medium text-ink-muted">Signed in as</dt>
            <dd className="mt-1 font-mono text-xs text-ink">{principal?.username} · {principal?.role}</dd>
          </div>
          <div className="rounded-md border border-border-hairline bg-surface-inset/35 p-3">
            <dt className="text-xs font-medium text-ink-muted">Access</dt>
            <dd className="mt-1 text-xs leading-5 text-ink">Browser sessions are separate from CLI and MCP access.</dd>
          </div>
          <div className="rounded-md border border-border-hairline bg-surface-inset/35 p-3">
            <dt className="text-xs font-medium text-ink-muted">Offline assets</dt>
            <dd className="mt-1 text-xs leading-5 text-ink">No webfonts, CDN scripts, hosted genome IDs, model API keys, or direct browser LLM connections.</dd>
          </div>
          <div className="rounded-md border border-border-hairline bg-surface-inset/35 p-3">
            <dt className="text-xs font-medium text-ink-muted">Lifecycle policy</dt>
            <dd className="mt-1 text-xs leading-5 text-ink">Only expired ephemeral historical generations and terminal work caches are automatic. CURRENT and whole-Run deletion are explicit.</dd>
          </div>
        </dl>
      </Panel>
    </div>
  );
}
