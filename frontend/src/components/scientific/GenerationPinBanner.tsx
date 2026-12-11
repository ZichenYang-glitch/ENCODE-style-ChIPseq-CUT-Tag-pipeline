import type { GenerationSummary } from '../../api/generated/models';
import { DigestCopy } from './DigestCopy';
import { StatusPill } from './StatusPill';

export function GenerationPinBanner({ generation }: { generation: GenerationSummary }) {
  return (
    <section
      aria-label="Pinned generation"
      className="panel flex flex-wrap items-center gap-x-4 gap-y-2 border-l-[3px] border-l-accent bg-surface-selected/50 px-3.5 py-2.5"
    >
      <span className="inline-flex items-center gap-1.5 rounded border border-status-published/40 bg-[var(--hw-tint-published)] px-2 py-0.5">
        <StatusPill status="PUBLISHED" label={generation.current ? 'CURRENT · Immutable' : 'Historical · Immutable'} />
      </span>
      <span className="inline-flex items-center gap-1.5 text-xs text-ink-muted">
        <span>Generation</span>
        <code className="metric-chip">{generation.generation_id}</code>
      </span>
      <span className="inline-flex items-center gap-1.5 text-xs text-ink-muted">
        <span>Attempt</span>
        <code className="metric-chip">{generation.attempt_id}</code>
      </span>
      <span className="inline-flex items-center gap-1.5 text-xs text-ink-muted">
        <span>Retention</span>
        <code className="metric-chip">{generation.retention_policy}</code>
      </span>
      <DigestCopy value={generation.manifest_sha256} label="Manifest SHA-256" showLabel />
    </section>
  );
}
