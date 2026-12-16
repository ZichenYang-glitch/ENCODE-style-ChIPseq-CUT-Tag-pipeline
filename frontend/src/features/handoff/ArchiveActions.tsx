import { type MutableRefObject, useEffect, useId, useLayoutEffect, useRef, useState } from 'react';
import { Download, FileArchive } from 'lucide-react';
import { Button } from '../../components/ui/button';
import { resultManifest, type ResultEntry } from '../../domain/handoff/resultInventory';
import { downloadResultZip, ResultZipError } from '../../domain/handoff/resultZip';
import { formatBytes } from './ResultFile';

interface ArchiveProps {
  runId: string;
  generationId: string;
  choices: MutableRefObject<DownloadChoices>;
  downloadable: ReadonlySet<string>;
  selected: ResultEntry[];
  bigWigs?: ResultEntry[];
  paging?: { busy: boolean; failed: boolean; load: () => void; cancel: () => void };
  onUnavailable: (id: string) => void;
}

export const totalBytes = (files: ResultEntry[]) =>
  files.reduce((sum, entry) => sum + entry.artifact.size_bytes, 0);

const unavailableMessage = (entry: ResultEntry) => `File unavailable · ${entry.path}. ZIP stopped.`;
const zipFailed = 'Could not create the ZIP. Try again.';

interface Plan {
  files: ResultEntry[];
  filename: string;
  bytes: number;
}

// Keep only the picks and the original plan's retry or pending save result.
export interface DownloadChoices {
  picked?: ReadonlySet<string>;
  resume?: ZipResume;
}

type ZipResume =
  | { state: 'error'; plan: Plan; message: string }
  | { state: 'cancelled'; plan: Plan }
  | { state: 'finalizing'; plan: Plan; result: ReturnType<typeof downloadResultZip> };

type Job =
  | ZipResume
  | { state: 'packing'; plan: Plan; filesDone: number; bytesDone: number }
  | { state: 'destination'; plan: Plan }
  | { state: 'saved' | 'sent'; plan: Plan };

export function ArchiveActions({
  runId, generationId, selected, bigWigs, paging, onUnavailable, choices, downloadable,
}: ArchiveProps) {
  const active = useRef<{ controller: AbortController; onRefresh: () => ZipResume } | null>(null);
  const [waiting, setWaiting] = useState(false);
  const missing = (file: ResultEntry) => !downloadable.has(file.artifact.artifact_id);
  const blocked = (files: ResultEntry[]) => files.some(missing);
  const [job, setJob] = useState<Job | undefined>(() => {
    const resume = choices.current.resume;
    return resume && !paging && !blocked(resume.plan.files) ? resume : undefined;
  });
  const actions = useRef<HTMLDivElement>(null);
  useLayoutEffect(() => {
    // Reveal a revalidated single-file ZIP on mount only. Leave later toggles to the user.
    if (!job || bigWigs) return;
    const details = actions.current?.closest('details');
    if (details) details.open = true;
  }, []);
  const retry = (job?.state === 'error' || job?.state === 'cancelled') && !blocked(job.plan.files) ? job : undefined;
  const resume = job?.state === 'finalizing' ? job : retry;
  useLayoutEffect(() => { choices.current.resume = resume; }, [choices, resume]);
  const retryDescription = useId();
  useLayoutEffect(() => () => {
    const transfer = active.current;
    if (!transfer) return;
    choices.current.resume = transfer.onRefresh();
    transfer.controller.abort();
  }, [choices]);

  // Aborting stops reads but cannot undo a disk close already in progress.
  // Only the remounted, revalidated job may display its eventual outcome.
  useEffect(() => {
    if (job?.state !== 'finalizing') return;
    const { plan } = job;
    const finish = (next: Job) => setJob(current => current === job ? next : current);
    void job.result.then(
      state => finish({ state, plan }),
      () => finish({ state: 'error', plan, message: zipFailed }),
    );
  }, [job]);

  // The selection can change while packing. Revoke only a plan that actually
  // contains the missing member, including one awaiting a save destination.
  const busy = job?.state === 'packing' || job?.state === 'finalizing';
  const pending = busy || job?.state === 'destination' ? job.plan : undefined;
  useLayoutEffect(() => {
    const file = pending?.files.find(missing);
    if (!pending || !file) return;
    active.current?.controller.abort();
    setJob({ state: 'error', plan: pending, message: unavailableMessage(file) });
  }, [pending, downloadable]);

  const finalizing = job?.state === 'finalizing' || (job?.state === 'packing' && job.filesDone === job.plan.files.length);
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
    let allFilesRead = false;
    setJob({ state: 'packing', plan, filesDone: 0, bytesDone: 0 });
    try {
      const result = downloadResultZip({
        runId, generationId, files: plan.files, filename: plan.filename, signal,
        manifest: resultManifest(runId, generationId, plan.files),
        onProgress: (progress) => {
          if (signal.aborted) return;
          allFilesRead = progress.filesDone === plan.files.length;
          setJob({ state: 'packing', plan, ...progress });
        },
      });
      active.current = {
        controller,
        onRefresh: () => allFilesRead ? { state: 'finalizing', plan, result } : { state: 'cancelled', plan },
      };
      const state = await result;
      signal.throwIfAborted();
      setJob({ state, plan });
    } catch (error) {
      if (signal.aborted) {
        setJob((current) => current?.state === 'packing' && current.plan === plan
          ? { state: 'cancelled', plan } : current);
      } else {
        let message = error instanceof ResultZipError ? error.message : zipFailed;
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
    <div ref={actions} className="min-w-0 space-y-2 text-xs max-sm:w-full">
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
              <Button size="sm" onClick={() => active.current?.controller.abort()}>Cancel ZIP</Button>
            )}
            {retry && (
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
