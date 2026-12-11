import type { GenerationSummary } from '../../api/generated/models';
import { DigestCopy } from './DigestCopy';
import { StatusPill } from './StatusPill';

export function GenerationPinBanner({ generation }: { generation: GenerationSummary }) {
  return (
    <section aria-label="Pinned generation" className="panel flex flex-wrap items-center gap-x-4 gap-y-2 border-l-2 border-l-accent px-3 py-2">
      <StatusPill status="PUBLISHED" label={generation.current ? 'CURRENT · Immutable' : 'Historical · Immutable'} />
      <span className="text-xs text-ink-muted">Generation <code className="metric text-ink">{generation.generation_id}</code></span>
      <span className="text-xs text-ink-muted">Attempt <code className="metric text-ink">{generation.attempt_id}</code></span>
      <DigestCopy value={generation.manifest_sha256} label="Manifest SHA-256" />
    </section>
  );
}
