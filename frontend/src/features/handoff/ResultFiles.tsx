import { useLayoutEffect, useRef, useState } from 'react';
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

interface DownloadProps {
  filename: string;
  load: (signal: AbortSignal) => Promise<Blob>;
  expectedBytes?: number;
  label?: string;
  qualifier?: string;
  primary?: boolean;
}

export function FileDownload({ filename, load, expectedBytes, label, qualifier, primary }: DownloadProps) {
  const active = useRef<AbortController | null>(null);
  const [state, setState] = useState<'idle' | 'pending' | 'sent' | { message: string; permanent: boolean }>('idle');
  const disabled = state === 'pending' || (typeof state === 'object' && state.permanent);

  // Each action is scoped to a keyed generation. A late response must never
  // start a download after the user leaves that version, even if fetch resolves.
  useLayoutEffect(() => () => active.current?.abort(), []);

  const download = async () => {
    if (active.current || disabled) return;
    const controller = new AbortController();
    active.current = controller;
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
      const reason = error instanceof ApiError ? unavailable[error.status] : undefined;
      setState(reason
        ? { message: `Unavailable · ${reason}`, permanent: true }
        : { message: 'Download failed. Try again.', permanent: false });
    } finally {
      active.current = null;
    }
  };

  return (
    <div className="min-w-0 max-w-full space-y-1.5 text-xs">
      <Button
        variant={primary ? 'primary' : 'secondary'}
        size={primary ? 'default' : 'sm'}
        className="max-w-full whitespace-normal"
        disabled={disabled}
        onClick={() => void download()}
      >
        <Download aria-hidden="true" size={15} className="shrink-0" />
        <span className="min-w-0 [overflow-wrap:anywhere]">
          {state === 'pending' ? 'Requesting…' : label ?? `Download ${filename}`}
          {qualifier && <span className="sr-only"> ({qualifier})</span>}
        </span>
      </Button>
      {state === 'sent' && <p role="status" className="text-ink-muted">Sent to browser</p>}
      {typeof state === 'object' && <p role="alert" className="text-status-failed">{state.message}</p>}
    </div>
  );
}

interface ResultsProps {
  runId: string;
  generationId: string;
  artifacts: RunArtifact[];
  pruned: ReadonlySet<string>;
  more: boolean;
  loadingMore: boolean;
  onLoadMore: () => void;
}

export function ResultFiles({ runId, generationId, artifacts, pruned, more, loadingMore, onLoadMore }: ResultsProps) {
  const single = artifacts.length === 1 && !more;
  return (
    <section aria-label="Result files" className="space-y-3">
      {artifacts.length > 0 ? (
        <>
          <ul className="divide-y divide-border-hairline rounded-xl bg-surface-inset/60">
            {artifacts.map((artifact) => {
              const id = artifact.artifact_id;
              const name = artifact.filename;
              const candidate = typeof name === 'string' && name === name.trim() && !/[\u202A-\u202E\u2066-\u2069]/.test(name) ? name : '';
              const filename = safeArtifactDownloadFilename(candidate, id);
              const isManifestName = filename.toLowerCase() === 'bundle.json';
              const primary = single && filename === candidate && !isManifestName;
              const valid = Number.isSafeInteger(artifact.size_bytes) && artifact.size_bytes >= 0;
              return (
                <li key={id} className="flex flex-wrap items-center justify-between gap-4 p-4 sm:p-5">
                  <div className="flex min-w-0 max-w-full items-start gap-3">
                    <span className="hidden rounded-lg bg-surface-selected p-2.5 text-status-running sm:block">
                      <FileText aria-hidden="true" size={20} />
                    </span>
                    <div className="min-w-0 space-y-1 [overflow-wrap:anywhere]">
                      <h3 className="text-sm font-semibold text-ink">{filename}</h3>
                      <p className="text-xs text-ink-muted">
                        {artifact.role}
                        {valid && <span className="metric" title={`${artifact.size_bytes} bytes`}> · {formatBytes(artifact.size_bytes)}</span>}
                        {!primary && <code className="metric"> · {id}</code>}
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
                      </details>
                    </div>
                  </div>
                  {pruned.has(id) ? (
                    <span className="text-sm text-status-filtered">Unavailable · File reclaimed.</span>
                  ) : valid ? (
                    <FileDownload
                      key={`${filename}/${artifact.size_bytes}`}
                      filename={filename}
                      label={isManifestName ? `Download result file ${filename}` : undefined}
                      qualifier={primary ? undefined : id}
                      expectedBytes={artifact.size_bytes}
                      primary={primary}
                      load={(signal) => downloadRunArtifact(runId, id, { generation_id: generationId }, { signal })}
                    />
                  ) : <span className="text-sm text-status-filtered">Unavailable · invalid file size</span>}
                </li>
              );
            })}
          </ul>
          <p className="text-xs text-ink-muted">
            Your browser handles each file separately. The server keeps its copy.
          </p>
        </>
      ) : !more && <p className="notice">No result files are listed for this generation.</p>}
      {more && <Button disabled={loadingMore} onClick={onLoadMore}>{loadingMore ? 'Loading files…' : 'Load more files'}</Button>}
    </section>
  );
}
