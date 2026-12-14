import { useMemo, useState } from 'react';
import { useInfiniteQuery } from '@tanstack/react-query';
import { Check, Copy } from 'lucide-react';
import { toast } from 'sonner';
import { listRunLogs } from '../../api/generated/runs/runs';
import { Button } from '../../components/ui/button';
import { Dialog, DialogContent, DialogDescription, DialogTitle } from '../../components/ui/dialog';

const TASK_STREAMS = ['.command.err', 'stdout', 'engine.log'] as const;
const ATTEMPT_STREAMS = ['stdout', 'stderr', 'engine.log'] as const;
export type LogStream = (typeof TASK_STREAMS | typeof ATTEMPT_STREAMS)[number];

export function buildLogArtifactId(attemptId: string, stream: LogStream, fallbackArtifactId?: string | null): string | undefined {
  const cleanAttempt = attemptId.trim();
  if (cleanAttempt && !cleanAttempt.includes('.')) {
    return `${cleanAttempt}.${stream === '.command.err' ? 'stderr' : stream}`;
  }
  return stream === '.command.err' ? (fallbackArtifactId || undefined) : undefined;
}

export function LogReader({
  runId,
  attemptId,
  taskKey,
  artifactId,
  onClose,
}: {
  runId: string;
  attemptId: string;
  taskKey: string;
  artifactId: string | null;
  onClose: () => void;
}) {
  const streams = artifactId ? TASK_STREAMS : ATTEMPT_STREAMS;
  const [stream, setStream] = useState<LogStream>(streams[0]);
  const [copied, setCopied] = useState(false);

  const requestArtifactId = buildLogArtifactId(attemptId, stream, artifactId);

  const query = useInfiniteQuery({
    queryKey: ['run-log', runId, attemptId, artifactId ? taskKey : null, requestArtifactId, stream],
    // An unqualified stream would silently read the latest attempt.
    enabled: Boolean(requestArtifactId),
    initialPageParam: undefined as string | undefined,
    queryFn: ({ pageParam }) =>
      listRunLogs(runId, {
        artifact_id: requestArtifactId,
        stream_name: stream,
        cursor: pageParam,
        limit: 200,
      }),
    getNextPageParam: (lastPage) => lastPage.next_cursor ?? undefined,
  });

  const chunks = useMemo(
    () => query.data?.pages.flatMap((page) => page.chunks) ?? [],
    [query.data],
  );
  const nextCursor = query.data?.pages.at(-1)?.next_cursor ?? null;
  const fullText = useMemo(() => chunks.map((chunk) => chunk.text).join(''), [chunks]);
  const lines = useMemo(() => (fullText ? fullText.replace(/\n$/, '').split('\n') : []), [fullText]);

  const copyLog = async () => {
    if (!fullText) return;
    await navigator.clipboard.writeText(fullText);
    setCopied(true);
    toast.success('Log excerpt copied');
    window.setTimeout(() => setCopied(false), 1_500);
  };

  return (
    <Dialog open onOpenChange={(open) => { if (!open) onClose(); }}>
      <DialogContent className="w-[min(72rem,calc(100vw-2rem))]">
        <DialogTitle>
          {artifactId ? 'Log' : 'Attempt logs'} · <code className="metric">{artifactId ? taskKey : attemptId}</code>
        </DialogTitle>
        <DialogDescription className="mt-1 text-xs text-ink-muted">
          {artifactId ? (
            <>Second click · attempt <code className="metric text-ink">{attemptId || '—'}</code> · cursor resume · no workdir, environment, or inferred sample identity</>
          ) : (
            <>Run <code className="metric text-ink">{runId}</code> · These streams cover the entire attempt and may include output from multiple tasks.</>
          )}
        </DialogDescription>

        <div className="mt-3 flex flex-wrap items-center justify-between gap-2">
          <div className="flex rounded-md border border-border-strong bg-surface-inset p-0.5" role="group" aria-label="Log stream">
            {streams.map((name) => (
              <Button
                key={name}
                size="sm"
                variant={stream === name ? 'primary' : 'ghost'}
                aria-pressed={stream === name}
                onClick={() => {
                  if (name !== stream) setStream(name);
                }}
              >
                <span className="font-mono text-[11px]">{name}</span>
              </Button>
            ))}
          </div>
          <Button size="sm" disabled={!fullText} onClick={() => void copyLog()}>
            {copied ? <Check aria-hidden="true" size={13} className="text-status-published" /> : <Copy aria-hidden="true" size={13} />}
            <span>{copied ? 'Copied' : 'Copy log'}</span>
          </Button>
        </div>

        {query.isError && fullText && (
          <p role="alert" className="notice notice-error mt-3">
            Log read failed. Resume from the last confirmed cursor; do not infer task state from missing logs.
          </p>
        )}

        <pre
          className="code-box mt-3 max-h-[55vh] min-h-48 whitespace-pre-wrap p-0"
          aria-label={artifactId ? 'Full task log' : 'Attempt log'}
        >
          {lines.length > 0 ? (
            <code className="block py-2">
              {lines.map((line, index) => (
                <span key={index} className="flex gap-3 px-3 leading-5 hover:bg-surface-selected/50">
                  <span aria-hidden="true" className="w-8 shrink-0 select-none text-right text-ink-muted/70 tnum">{index + 1}</span>
                  <span className="min-w-0 flex-1 break-words">{line || ' '}</span>
                </span>
              ))}
            </code>
          ) : !requestArtifactId || query.isError ? (
            <span role="alert" className="block p-3 text-status-failed">Log unavailable for this attempt. Try another stream.</span>
          ) : (
            <span className="block p-3 text-ink-muted">{query.isPending ? 'Loading log…' : 'No log bytes returned.'}</span>
          )}
        </pre>

        <div className="mt-3 flex flex-wrap items-center justify-between gap-2">
          <span className="metric text-xs text-ink-muted">
            {lines.length} line(s) · {chunks.length} chunk(s) · next_cursor={nextCursor ?? 'null'}
          </span>
          <div className="flex gap-2">
            {query.hasNextPage && (
              <Button size="sm" disabled={query.isFetchingNextPage} onClick={() => void query.fetchNextPage()}>
                {query.isFetchingNextPage ? 'Loading next cursor…' : 'Load next cursor'}
              </Button>
            )}
            <Button variant="primary" size="sm" onClick={onClose}>Close log</Button>
          </div>
        </div>
      </DialogContent>
    </Dialog>
  );
}
