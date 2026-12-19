import type { RunArtifact, TrackInventoryItem } from '../../api/generated/models';
import { safeArtifactDownloadFilename } from './artifactDownload';

export interface ResultEntry {
  artifact: RunArtifact;
  kind: 'sample' | 'experiment' | 'run' | 'other';
  owner: string | null;
  bigWig: boolean;
  path: string;
}

// listRunArtifacts forwards these catalog fields beyond the required OpenAPI projection.
interface CatalogArtifact extends RunArtifact {
  scope?: { kind?: unknown; id?: unknown };
  sample_id?: unknown;
  experiment_id?: unknown;
  format?: unknown;
  format_profile?: unknown;
  sha256?: unknown;
}

function hasId(value: unknown): value is string {
  return typeof value === 'string' && value.trim() !== '';
}

export function ownership({ scope, sample_id, experiment_id, entity_level }: CatalogArtifact): Pick<ResultEntry, 'kind' | 'owner'> {
  if (scope !== undefined) {
    const { kind, id } = scope ?? {};
    if (kind === 'run') return { kind, owner: null };
    if ((kind === 'sample' || kind === 'experiment') && hasId(id)) return { kind, owner: id };
  } else {
    // G1 catalogs carry flat owner IDs. Never infer a sample from a filename or role.
    if (hasId(sample_id) && !experiment_id) return { kind: 'sample', owner: sample_id };
    if (hasId(experiment_id) && !sample_id) return { kind: 'experiment', owner: experiment_id };
    if (!sample_id && !experiment_id && entity_level === 'run') return { kind: 'run', owner: null };
  }
  return { kind: 'other', owner: null };
}

function isBigWig(format: unknown) {
  return typeof format === 'string' && format.toLowerCase() === 'bigwig';
}

function portableName(raw: string) {
  // Keep non-Latin labels readable. Leave room for collision prefixes even
  // when every code point occupies four bytes in the UTF-8 ZIP directory.
  const letters = Array.from(raw.normalize('NFC').replace(/[^\p{L}\p{M}\p{Nd}_. -]/gu, '_'));
  const short = letters.length > 60 ? [...letters.slice(0, 39), '_', ...letters.slice(-20)] : letters;
  const name = short.join('').replace(/^[ .]+|[ .]+$/g, '') || '_';
  return /^(con|prn|aux|nul|com\d|lpt\d) *(\.|$)/i.test(name) ? `_${name}` : name;
}

export function resultInventory(artifacts: readonly RunArtifact[], tracks: readonly TrackInventoryItem[]): ResultEntry[] {
  const nativeBigWigs = new Set(tracks
    .filter((t) => isBigWig(t.format) && (!('converter_id' in t) || t.converter_id === 'native'))
    .map((t) => `${t.generation_id}/${t.artifact_id}`));

  const folders = new Map<string, string>();
  const counts = new Map<string, number>();
  function allocate(parent: string, raw: string) {
    const name = portableName(raw);
    const key = `${parent}/${name}`.toLowerCase();
    const count = (counts.get(key) ?? 0) + 1;
    counts.set(key, count);
    // Parentheses are reserved for collisions, even on case-insensitive filesystems.
    return count === 1 ? `${parent}/${name}` : `${parent}/(${count}) ${name}`;
  }

  return artifacts.map((artifact: CatalogArtifact) => {
    const { kind, owner } = ownership(artifact);
    let folder: string = kind;
    if (owner !== null) {
      // Preserve exact owner identity, including significant trailing spaces.
      const key = `${kind}/${owner}`;
      folder = folders.get(key) ?? allocate(`${kind}s`, owner);
      folders.set(key, folder);
    }
    const { filename, artifact_id, generation_id, format, format_profile } = artifact;
    const name = safeArtifactDownloadFilename(typeof filename === 'string' ? filename : '', artifact_id);
    const bigWig = isBigWig(format) || isBigWig(format_profile) || nativeBigWigs.has(`${generation_id}/${artifact_id}`);
    return { artifact, kind, owner, bigWig, path: allocate(folder, name) };
  });
}

export function resultManifest(runId: string, generationId: string, entries: readonly ResultEntry[]): string {
  const files = entries.map(({ artifact, kind, owner, path }) => {
    const { artifact_id, size_bytes, sha256 }: CatalogArtifact = artifact;
    return {
      artifact_id, path, size_bytes,
      sample_id: kind === 'sample' ? owner : undefined,
      experiment_id: kind === 'experiment' ? owner : undefined,
      sha256: typeof sha256 === 'string' && /^[a-f0-9]{64}$/.test(sha256) ? sha256 : undefined,
    };
  });
  return JSON.stringify({ run_id: runId, generation_id: generationId, files }, null, 2);
}
