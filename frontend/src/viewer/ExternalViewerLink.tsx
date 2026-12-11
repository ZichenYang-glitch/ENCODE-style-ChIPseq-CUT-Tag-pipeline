import { ExternalLink } from 'lucide-react';

export function ExternalViewerLink({ runId, generationId, artifactId }: { runId: string; generationId: string; artifactId: string }) {
  const query = new URLSearchParams({ run_id: runId, generation_id: generationId, artifact_id: artifactId });
  return <a className="button-secondary inline-flex" href={`/viewer.html?${query}`} target="_blank" rel="noopener noreferrer"><ExternalLink aria-hidden="true" size={13} /> Open pinned track</a>;
}
