import { useQuery } from '@tanstack/react-query';
import { listWorkflows } from '../api/generated/workflows/workflows';
import { MembersPanel } from '../features/members/MembersPanel';
import { EnvironmentStrip } from '../features/packs/EnvironmentStrip';
import { Panel, PanelHeader } from '../components/ui/panel';
import { useAuth } from '../app/auth';

export function SystemPage() {
  const query = useQuery({ queryKey: ['workflows'], queryFn: () => listWorkflows() });
  const { principal } = useAuth();
  return (
    <div className="mx-auto max-w-5xl space-y-3">
      {query.data ? (
        <EnvironmentStrip environment={query.data.environment} />
      ) : (
        <div className="panel space-y-2 p-3" role="status">
          <div className="skeleton-bar w-48" />
          <p className="m-0 text-xs text-ink-muted">Loading doctor projection…</p>
        </div>
      )}
      {principal?.role === 'admin' && <MembersPanel key={principal.user_id} adminId={principal.user_id} />}
      <Panel>
        <PanelHeader title="System · local control plane" />
        <dl className="m-0 grid gap-3 p-4 text-sm sm:grid-cols-2">
          <div className="rounded-md border border-border-hairline bg-surface-inset/35 p-3">
            <dt className="text-xs font-medium text-ink-muted">Signed-in principal</dt>
            <dd className="mt-1 font-mono text-xs text-ink">{principal?.username} · {principal?.role}</dd>
          </div>
          <div className="rounded-md border border-border-hairline bg-surface-inset/35 p-3">
            <dt className="text-xs font-medium text-ink-muted">Credential rails</dt>
            <dd className="mt-1 text-xs leading-5 text-ink">Browser HttpOnly Cookie + CSRF; CLI/MCP scoped Bearer. Never mixed or downgraded.</dd>
          </div>
          <div className="rounded-md border border-border-hairline bg-surface-inset/35 p-3">
            <dt className="text-xs font-medium text-ink-muted">Offline assets</dt>
            <dd className="mt-1 text-xs leading-5 text-ink">No webfonts, CDN scripts, hosted genome IDs, model API keys, or direct browser LLM connections.</dd>
          </div>
          <div className="rounded-md border border-border-hairline bg-surface-inset/35 p-3">
            <dt className="text-xs font-medium text-ink-muted">Lifecycle policy</dt>
            <dd className="mt-1 text-xs leading-5 text-ink">Plan A: only expired ephemeral historical generations and terminal work caches are automatic. CURRENT and whole-Run deletion are explicit.</dd>
          </div>
        </dl>
      </Panel>
    </div>
  );
}
