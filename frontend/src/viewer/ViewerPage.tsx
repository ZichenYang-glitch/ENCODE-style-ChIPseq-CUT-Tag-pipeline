import { useQuery } from '@tanstack/react-query';
import { QueryClient, QueryClientProvider } from '@tanstack/react-query';
import { getRunBrowserSession } from '../api/generated/viewer/viewer';
import { StatusPill } from '../components/scientific/StatusPill';

function PinnedTrack() {
  const params = new URLSearchParams(window.location.search);
  const runId = params.get('run_id') ?? '';
  const generationId = params.get('generation_id') ?? '';
  const artifactId = params.get('artifact_id') ?? '';
  const query = useQuery({ queryKey: ['viewer-track', runId, generationId, artifactId], queryFn: () => getRunBrowserSession(runId, { generation_id: generationId }), enabled: Boolean(runId && generationId && artifactId), retry: false });
  const track = query.data?.tracks.find((item) => item.artifact_id === artifactId && item.generation_id === generationId);
  return <main className="mx-auto max-w-5xl p-4"><h1 className="text-lg">Pinned Track Inventory</h1><p className="notice">Run/Generation scope only · offline v1.0 inventory · no hosted genome ID or external viewer runtime.</p>{query.isError && <p role="alert" className="notice notice-error">410/GONE or unavailable track. No CURRENT fallback was attempted.</p>}{track ? <section className="panel mt-3 p-4"><StatusPill status={track.status === 'ready' ? 'READY' : track.status === 'deferred' ? 'DEFERRED' : 'UNINDEXABLE'} /><h2>{track.name}</h2><dl className="text-sm"><dt>Run</dt><dd className="metric">{runId}</dd><dt>Generation</dt><dd className="metric">{generationId}</dd><dt>Artifact</dt><dd className="metric">{artifactId}</dd><dt>Reason</dt><dd>{track.reason_code ?? '—'}</dd></dl></section> : query.data && <p role="alert" className="notice notice-error">The requested Run/Generation/Artifact identity was not present; mismatched tracks were rejected.</p>}</main>;
}

export function ViewerPage() {
  return <QueryClientProvider client={new QueryClient()}><PinnedTrack /></QueryClientProvider>;
}
