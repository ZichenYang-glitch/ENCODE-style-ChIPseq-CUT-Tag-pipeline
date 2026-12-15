import { useEffect, useId, useLayoutEffect, useRef, useState } from 'react';
import { Download, FileArchive } from 'lucide-react';
import { Button } from '../../components/ui/button';
import { resultManifest, type ResultEntry } from '../../domain/handoff/resultInventory';
import { downloadResultZip, ResultZipError } from '../../domain/handoff/resultZip';
import { formatBytes, hasValidSize } from './ResultFile';

interface ArchiveProps {
  runId: string;
  generationId: string;
  selected: ResultEntry[];
  bigWigs?: ResultEntry[];
  paging?: { busy: boolean; failed: boolean; load: () => void; cancel: () => void };
  unavailable: ReadonlySet<string>;
  onUnavailable: (id: string) => void;
}

export const totalBytes = (files: ResultEntry[]) =>
  files.reduce((sum, entry) => sum + entry.artifact.size_bytes, 0);

const unavailableMessage = (entry: ResultEntry) => `File unavailable · ${entry.path}. ZIP stopped.`;

interface Plan {
  files: ResultEntry[];
  filename: string;
  bytes: number;
}

type Job =
  | { state: 'packing'; plan: Plan; filesDone: number; bytesDone: number }
  | { state: 'destination'; plan: Plan }
  | { state: 'error'; plan: Plan; message: string }
  | { state: 'saved' | 'sent' | 'cancelled'; plan: Plan };

export function ArchiveActions({ runId, generationId, selected, bigWigs, paging, unavailable, onUnavailable }: ArchiveProps) {
  const active = useRef<AbortController | null>(null);
  const [waiting, setWaiting] = useState(false);
  const [job, setJob] = useState<Job>();
  const retryDescription = useId();
  useLayoutEffect(() => () => active.current?.abort(), []);

  // The selection can change while packing. Revoke only a plan that actually
  // contains the missing member, including one awaiting a save destination.
  const pending = job?.state === 'packing' || job?.state === 'destination' ? job.plan : undefined;
  useLayoutEffect(() => {
    if (!pending || !unavailable.size) return;
    const missing = pending.files.find(({ artifact }) => unavailable.has(artifact.artifact_id));
    if (!missing) return;
    active.current?.abort();
    setJob({ state: 'error', plan: pending, message: unavailableMessage(missing) });
  }, [pending, unavailable]);

  const busy = job?.state === 'packing';
  const finalizing = job?.state === 'packing' && job.filesDone === job.plan.files.length;
  const blocked = (files: ResultEntry[]) =>
    files.some(({ artifact }) => unavailable.has(artifact.artifact_id) || !hasValidSize(artifact));
  const incomplete = bigWigs && blocked(bigWigs);
  const start = (files: ResultEntry[], suffix: string) => {
    const id = generationId.replace(/[^A-Za-z0-9_.-]/g, '_');
    void pack({ files, bytes: totalBytes(files), filename: `helixweave-${id}-${suffix}.zip` });
  };

  // Keep a snapshot through retries, even if the user edits the selection.
  const pack = async (plan: Plan) => {
    if (active.current || !plan.files.length || blocked(plan.files)) return;
    const controller = new AbortController();
    const { signal } = controller;
    active.current = controller;
    setJob({ state: 'packing', plan, filesDone: 0, bytesDone: 0 });
    try {
      const state = await downloadResultZip({
        runId, generationId, files: plan.files, filename: plan.filename, signal,
        manifest: resultManifest(runId, generationId, plan.files),
        onProgress: (progress) => {
          if (!signal.aborted) setJob({ state: 'packing', plan, ...progress });
        },
      });
      signal.throwIfAborted();
      setJob({ state, plan });
    } catch (error) {
      if (signal.aborted) {
        setJob((current) => current?.state === 'packing' && current.plan === plan
          ? { state: 'cancelled', plan } : current);
      } else {
        let message = error instanceof ResultZipError ? error.message : 'Could not create the ZIP. Try again.';
        if (error instanceof ResultZipError && error.unavailableId) {
          const failed = plan.files.find((entry) => entry.artifact.artifact_id === error.unavailableId);
          if (failed) {
            onUnavailable(error.unavailableId);
            message = unavailableMessage(failed);
          }
        }
        setJob({ state: 'error', plan, message });
      }
    } finally {
      active.current = null;
    }
  };

  useEffect(() => {
    if (paging || !waiting) return;
    setWaiting(false);
    if (bigWigs?.length && !incomplete) start(bigWigs, 'bigwig');
  }, [paging, waiting, bigWigs, incomplete]);

  if (paging) {
    return (
      <Button size="sm" disabled={!waiting && (paging.busy || paging.failed)} onClick={() => {
        if (waiting) paging.cancel();
        else paging.load();
        setWaiting(!waiting);
      }}>
        <Download aria-hidden size={15} /> {waiting ? 'Cancel BigWig download' : 'Download all BigWig'}
      </Button>
    );
  }

  return (
    <div className="min-w-0 space-y-2 text-xs max-sm:w-full">
      <div className="flex flex-wrap items-center gap-2 max-sm:flex-col max-sm:items-stretch max-sm:[&>button]:min-h-10">
        {bigWigs && bigWigs.length > 0 && (
          <Button size="sm" disabled={busy || incomplete} onClick={() => start(bigWigs, 'bigwig')}>
            <Download aria-hidden size={15} />
            Download all BigWig · {bigWigs.length} {bigWigs.length === 1 ? 'file' : 'files'}
            {!incomplete && ` (${formatBytes(totalBytes(bigWigs))})`}
          </Button>
        )}
        <Button
          size="sm" variant={bigWigs ? 'primary' : 'secondary'}
          disabled={busy || !selected.length || blocked(selected)}
          onClick={() => start(selected, 'results')}
        >
          <FileArchive aria-hidden size={15} />
          {bigWigs ? 'Download selected ZIP' : 'Download ZIP with manifest'}
        </Button>
      </div>
      {incomplete && <p className="text-status-filtered">Some BigWig files are unavailable. Select available files individually.</p>}
      {job && (
        <div className="space-y-1 rounded-lg bg-surface-inset p-3 text-ink">
          <div className="flex flex-wrap items-center justify-between gap-2">
            <p className="min-w-0 [overflow-wrap:anywhere]" role={job.state === 'error' ? 'alert' : 'status'}>
              {finalizing && 'Finalizing ZIP…'}
              {job.state === 'packing' && !finalizing && `Packing ZIP · ${job.filesDone}/${job.plan.files.length} files · ${formatBytes(job.bytesDone)} of ${formatBytes(job.plan.bytes)}`}
              {job.state === 'destination' && 'File list ready. Choose where to save the ZIP.'}
              {job.state === 'sent' && 'ZIP sent to browser. Check downloads for save status.'}
              {job.state === 'saved' && 'ZIP saved to disk.'}
              {job.state === 'cancelled' && 'ZIP cancelled.'}
              {job.state === 'error' && job.message}
            </p>
            {job.state === 'destination' && (
              <Button size="sm" onClick={() => void pack(job.plan)}>Choose save location</Button>
            )}
            {job.state === 'packing' && !finalizing && (
              <Button size="sm" onClick={() => active.current?.abort()}>Cancel ZIP</Button>
            )}
            {(job.state === 'error' || job.state === 'cancelled') && !blocked(job.plan.files) && (
              <div className="flex min-w-0 flex-wrap items-center gap-2">
                <span id={retryDescription} className="min-w-0 [overflow-wrap:anywhere]">
                  Original ZIP · {job.plan.files.slice(0, 2).map((file) => file.path).join(' · ')}
                  {job.plan.files.length > 2 && ` · +${job.plan.files.length - 2} more`}
                </span>
                <Button size="sm" aria-describedby={retryDescription} onClick={() => void pack(job.plan)}>Retry same ZIP</Button>
              </div>
            )}
          </div>
          {job.state === 'packing' && (
            <progress
              aria-label="ZIP progress"
              className="block h-1.5 w-full accent-accent"
              max={job.plan.bytes || job.plan.files.length}
              value={job.plan.bytes ? job.bytesDone : job.filesDone}
            />
          )}
          <p className="text-ink-muted [overflow-wrap:anywhere]">
            {job.plan.filename} · {job.plan.files.length} {job.plan.files.length === 1 ? 'file' : 'files'}
            {busy && ' · Keep this tab open.'}
          </p>
        </div>
      )}
    </div>
  );
}
