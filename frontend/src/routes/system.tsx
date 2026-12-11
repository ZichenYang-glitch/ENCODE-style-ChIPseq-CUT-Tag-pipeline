import { useQuery } from '@tanstack/react-query';
import { listWorkflows } from '../api/generated/workflows/workflows';
import { EnvironmentStrip } from '../features/packs/EnvironmentStrip';
import { Panel, PanelHeader } from '../components/ui/panel';
import { useAuth } from '../app/auth';

export function SystemPage() {
  const query = useQuery({ queryKey: ['workflows'], queryFn: () => listWorkflows() });
  const { principal } = useAuth();
  return <div className="mx-auto max-w-5xl space-y-3">{query.data ? <EnvironmentStrip environment={query.data.environment} /> : <p role="status">Loading doctor projection…</p>}<Panel><PanelHeader title="System · local control plane" /><dl className="grid gap-3 p-4 text-sm sm:grid-cols-2"><div><dt className="text-ink-muted">Signed-in principal</dt><dd>{principal?.username} · {principal?.role}</dd></div><div><dt className="text-ink-muted">Credential rails</dt><dd>Browser HttpOnly Cookie + CSRF; CLI/MCP scoped Bearer. Never mixed or downgraded.</dd></div><div><dt className="text-ink-muted">Offline assets</dt><dd>No webfonts, CDN scripts, hosted genome IDs, model API keys, or direct browser LLM connections.</dd></div><div><dt className="text-ink-muted">Lifecycle policy</dt><dd>Plan A: only expired ephemeral historical generations and terminal work caches are automatic. CURRENT and whole-Run deletion are explicit.</dd></div></dl></Panel></div>;
}
