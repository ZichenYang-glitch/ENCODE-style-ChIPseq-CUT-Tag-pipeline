import { type ReactNode, useLayoutEffect, useRef, useState } from 'react';
import { Download, FileText } from 'lucide-react';
import { ApiError } from '../../api/fetcher';
import type { RunArtifact } from '../../api/generated/models';
import { downloadRunArtifact } from '../../api/generated/runs/runs';
import { Button } from '../../components/ui/button';
import { safeArtifactDownloadFilename, saveArtifactBlob } from '../../domain/handoff/artifactDownload';

export function formatBytes(bytes: number | null | undefined): string {
  if (bytes == null || !Number.isSafeInteger(bytes) || bytes < 0) return '—';
  if (bytes < 1024) return `${bytes} B`;
  const units = ['KiB', 'MiB', 'GiB', 'TiB'];
  let val = bytes / 1024;
  let idx = 0;
  while (val >= 1024 && idx < units.length - 1) {
    val /= 1024;
    idx += 1;
  }
  return `${val.toFixed(1)} ${units[idx]}`;
}

const unavailable: Record<number, string> = {
  401: 'Sign in to access this file.',
  403: 'Access denied.',
  404: 'File not found.',
  410: 'File reclaimed.',
};

export function fileAccessError(error: unknown) {
  return error instanceof ApiError ? unavailable[error.status] : undefined;
}

export function hasValidSize(file: RunArtifact) {
  return Number.isSafeInteger(file.size_bytes) && file.size_bytes >= 0;
}

type State = 'pending' | 'sent' | { message: string; permanent: boolean };

// Keep pending downloads alive when search, collapse or pagination hides a row.
export function useFileDownloads(blocked?: ReadonlySet<string>) {
  const active = useRef(new Map<string, AbortController>()).current;
  const [states, setStates] = useState(new Map<string, State>());
  useLayoutEffect(() => () => active.forEach((controller) => controller.abort()), [active]);
  // A later inventory page or a parallel ZIP can revoke an active download.
  useLayoutEffect(() => {
    if (!blocked?.size) return;
    const stopped: string[] = [];
    for (const [id, controller] of active) {
      if (!blocked.has(id) || controller.signal.aborted) continue;
      controller.abort();
      stopped.push(id);
    }
    if (stopped.length) setStates((previous) => {
      const next = new Map(previous);
      for (const id of stopped) if (next.get(id) === 'pending') next.delete(id);
      return next;
    });
  }, [active, blocked]);
  return { active, states, setStates };
}

interface DownloadProps {
  downloads: ReturnType<typeof useFileDownloads>;
  fileKey: string;
  compact?: boolean;
  filename: string;
  load: (signal: AbortSignal) => Promise<Blob>;
  expectedBytes?: number;
  label?: string;
  qualifier?: string;
  primary?: boolean;
  blocked?: boolean;
  onUnavailable?: () => void;
}

export function FileDownload({
  downloads, fileKey, filename, load, expectedBytes, label, qualifier, primary, compact, blocked, onUnavailable,
}: DownloadProps) {
  const { active, states, setStates } = downloads;
  const state = states.get(fileKey);
  const setState = (next: State) => setStates((previous) => new Map(previous).set(fileKey, next));
  const disabled = blocked || state === 'pending' || (typeof state === 'object' && state.permanent);

  const download = async () => {
    if (active.has(fileKey) || disabled) return;
    const controller = new AbortController();
    active.set(fileKey, controller);
    setState('pending');
    try {
      const bytes = await load(controller.signal);
      if (controller.signal.aborted) return;
      if (expectedBytes !== undefined && bytes.size !== expectedBytes) {
        setState({ message: 'File size differs from the inventory. Download stopped.', permanent: false });
        return;
      }
      saveArtifactBlob(bytes, filename);
      setState('sent');
    } catch (error) {
      if (controller.signal.aborted) return;
      const reason = fileAccessError(error);
      if (reason) onUnavailable?.();
      setState(reason
        ? { message: `Unavailable · ${reason}`, permanent: true }
        : { message: 'Download failed. Try again.', permanent: false });
    } finally {
      active.delete(fileKey);
    }
  };

  return (
    <div className="min-w-0 max-w-full space-y-1.5 text-xs">
      <Button
        variant={primary ? 'primary' : 'secondary'}
        size={primary ? 'default' : 'sm'}
        className={compact ? 'max-w-full whitespace-normal max-sm:min-h-9 max-sm:min-w-9' : 'max-w-full whitespace-normal'}
        title={compact ? `Download ${filename}` : undefined}
        disabled={disabled}
        onClick={() => void download()}
      >
        <Download aria-hidden="true" size={15} className="shrink-0" />
        <span className={compact && state !== 'pending' ? 'min-w-0 max-sm:sr-only [overflow-wrap:anywhere]' : 'min-w-0 whitespace-pre-wrap [overflow-wrap:anywhere]'}>
          {state === 'pending' ? 'Requesting…' : label ?? (
            <>Download<span className={compact ? 'sr-only' : undefined}> {filename}</span></>
          )}
          {qualifier && <span className="sr-only"> ({qualifier})</span>}
        </span>
      </Button>
      {blocked && typeof state !== 'object' && <p className="text-status-filtered">File unavailable</p>}
      {!blocked && state === 'sent' && <p role="status" className="text-ink-muted">Sent to browser</p>}
      {typeof state === 'object' && <p role="alert" className="text-status-failed">{state.message}</p>}
    </div>
  );
}

interface FileProps {
  downloads: DownloadProps['downloads'];
  bigWig?: boolean;
  runId: string;
  generationId: string;
  artifact: RunArtifact;
  single?: boolean;
  showId?: boolean;
  compact?: boolean;
  pruned: ReadonlySet<string>;
  unavailable: ReadonlySet<string>;
  onUnavailable: (id: string) => void;
  children?: ReactNode;
}

export function resultFilename({ filename: name, artifact_id: id }: RunArtifact) {
  const candidate = typeof name === 'string' && name === name.trim() && !/[\u202A-\u202E\u2066-\u2069]/.test(name) ? name : '';
  return safeArtifactDownloadFilename(candidate, id);
}

export function ResultFile({ runId, generationId, artifact, downloads, bigWig, single, showId, compact, pruned, unavailable, onUnavailable, children }: FileProps) {
  const id = artifact.artifact_id;
  const filename = resultFilename(artifact);
  const isManifestName = filename.toLowerCase() === 'bundle.json';
  const primary = single && filename === artifact.filename && !isManifestName;
  const valid = hasValidSize(artifact);
  return (
    <div className={compact ? 'flex min-w-0 flex-1 flex-wrap items-center justify-between gap-2' : 'flex flex-wrap items-center justify-between gap-4 p-4 sm:p-5'}>
      <div className="flex min-w-0 max-w-full items-start gap-3">
        {!compact && <span className="hidden rounded-lg bg-surface-selected p-2.5 text-status-running sm:block">
          <FileText aria-hidden="true" size={20} />
        </span>}
        <div className="min-w-0 space-y-1 [overflow-wrap:anywhere]">
          <h3 className="text-sm font-medium text-ink">{filename}</h3>
          <p className="text-xs text-ink-muted">
            {artifact.role}{bigWig && ' · BigWig'}
            {valid && <span className="metric" title={`${artifact.size_bytes} bytes`}> · {formatBytes(artifact.size_bytes)}</span>}
            {!primary && (!compact || showId) && <code className="metric"> · {id}</code>}
          </p>
          <details className="text-xs text-ink-muted">
            <summary className="w-fit cursor-pointer hover:text-ink">File details</summary>
            <dl className="mt-2 grid grid-cols-[auto_1fr] gap-x-3 gap-y-1">
              <dt>Artifact ID</dt><dd className="metric">{id}</dd>
              <dt>Entity</dt><dd>{artifact.entity_level}</dd>
              <dt>Unit</dt><dd>{artifact.unit}</dd>
              <dt>Scaling</dt><dd>{artifact.scaling}</dd>
              <dt>Protocol</dt><dd>{artifact.protocol}</dd>
              <dt>Bytes</dt><dd className="metric">{valid ? artifact.size_bytes : 'Unknown'}</dd>
            </dl>
            {children}
          </details>
        </div>
      </div>
      {pruned.has(id) ? (
        <span className="text-sm text-status-filtered">Unavailable · File reclaimed.</span>
      ) : valid ? (
        <FileDownload
          downloads={downloads}
          fileKey={id}
          compact={compact}
          filename={filename}
          label={isManifestName ? `Download result file ${filename}` : undefined}
          qualifier={primary ? undefined : id}
          expectedBytes={artifact.size_bytes}
          primary={primary}
          blocked={unavailable.has(id)}
          onUnavailable={() => onUnavailable(id)}
          load={(signal) => downloadRunArtifact(runId, id, { generation_id: generationId }, { signal })}
        />
      ) : <span className="text-sm text-status-filtered">Unavailable · invalid file size</span>}
    </div>
  );
}
