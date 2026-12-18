import { useEffect, useMemo, useRef, useState, type MouseEvent } from 'react';
import { CancelledError, useInfiniteQuery, useMutation, useQuery, useQueryClient } from '@tanstack/react-query';
import { AlertOctagon, Play, RotateCcw, Square, X } from 'lucide-react';
import { useSearchParams } from 'react-router-dom';
import { cancelRun, getRun, getRunTaskEvidence, startRun } from '../../api/generated/runs/runs';
import type { RunRecord, TaskEvidenceItem, TaskEvidenceResponse, TaskExecution } from '../../api/generated/models';
import { ApiError } from '../../api/fetcher';
import { RunStatusPill, StatusGlyph, StatusPill, statusTone } from '../../components/scientific/StatusPill';
import { hasResumeTarget, publicId, type ResumeTarget } from '../../domain/run';
import { DigestCopy } from '../../components/scientific/DigestCopy';
import { SampleIdentity } from '../../components/SampleIdentity';
import { Button } from '../../components/ui/button';
import { Dialog, DialogContent, DialogDescription, DialogTitle } from '../../components/ui/dialog';
import { useAgentContext } from '../../app/agent-context';
import { LogReader } from './LogReader';
import { useLatestPreflight, usePreflight } from './usePreflight';

const executions: (TaskExecution | 'ALL')[] = ['ALL', 'FAILED', 'RUNNING', 'CACHED', 'SUCCEEDED', 'ABORTED', 'INTERRUPTED', 'UNKNOWN', 'PENDING'];

type ExtendedRunRecord = RunRecord & {
  last_attempt_id?: string | null;
  current_generation_id?: string | null;
  cache_state?: string | null;
};

type ExtendedRunResponse = {
  run: RunRecord;
  attempts?: Array<{ attempt_id?: string | null }>;
};

type StartAction = { mode: 'initial'; target: RunRecord } | { mode: 'resume'; target: ResumeTarget };

function sameResumeTarget(target: ResumeTarget, current?: RunRecord) {
  return current?.resume_eligible && target.run_id === current.run_id && target.revision === current.revision &&
    target.parent_attempt_id === current.parent_attempt_id && target.cache_envelope_sha256 === current.cache_envelope_sha256;
}

const resumeChanged = 'The run changed. Review the latest run status before resuming.';

function readRunPlanes(run: RunRecord) {
  const ext = run as ExtendedRunRecord;
  return {
    lastAttemptId: typeof ext.last_attempt_id === 'string' && ext.last_attempt_id ? ext.last_attempt_id : null,
    currentGenerationId: typeof ext.current_generation_id === 'string' && ext.current_generation_id ? ext.current_generation_id : null,
    cacheState: typeof ext.cache_state === 'string' && ext.cache_state ? ext.cache_state : null,
  };
}

function runActionError(error: unknown, fallback: string | null): string | null {
  if (!(error instanceof ApiError)) return fallback;
  const detail = error.issues.find((issue) => issue.code === 'PACK_VERSION_UNAVAILABLE' || issue.code === 'REFERENCE_UNAVAILABLE');
  return `${error.status} ${detail?.code ?? error.code} · ${detail?.message ?? error.message}`;
}

function cancellationError(error: unknown): string {
  const fallback = 'Could not confirm cancellation. Check the latest run status.';
  if (!(error instanceof ApiError) || error.status !== 409) return fallback;
  if (error.code === 'PUBLISH_IN_PROGRESS') return '409 PUBLISH_IN_PROGRESS · Publication had already started.';
  if (error.code === 'REVISION_CONFLICT') return '409 REVISION_CONFLICT · The run changed. Review the latest status and active attempt.';
  return `409 ${error.code} · ${fallback}`;
}

type EvidenceLoss = 'denied' | 'gone' | 'trace_unavailable' | 'unavailable';
type EvidencePage = Pick<TaskEvidenceResponse, 'attempt_id' | 'items' | 'next_cursor'> & { loss?: EvidenceLoss };

async function readEvidencePage(runId: string, attemptId: string, execution: TaskExecution | 'ALL', cursor?: string): Promise<EvidencePage> {
  const lost = (loss: EvidenceLoss, id = attemptId) => ({ attempt_id: id, items: [], next_cursor: null, loss });
  let page: TaskEvidenceResponse;
  try {
    page = await getRunTaskEvidence(runId, {
      attempt_id: attemptId || undefined,
      execution: execution === 'ALL' ? undefined : execution,
      cursor,
    });
  } catch (error) {
    // A definitive loss must survive a later failed fetch. Leave transient retries to Query.
    if (error instanceof ApiError) {
      if (error.status === 401 || error.status === 403) return lost('denied');
      if (error.status === 404 || error.status === 410) return lost('gone');
    }
    throw error;
  }
  const { attempt_id, items, next_cursor } = page;
  if (page.run_id !== runId || (attemptId && attempt_id !== attemptId) ||
      items.some(item => !attempt_id || item.attempt_id !== attempt_id || !publicId.test(item.task_key))) {
    return lost('unavailable');
  }
  if (page.issues?.some(issue => issue.code === 'TRACE_UNAVAILABLE')) {
    return lost('trace_unavailable', attempt_id);
  }
  if (!next_cursor && !page.complete) {
    return lost('unavailable', attempt_id);
  }
  return { attempt_id, items, next_cursor };
}

function formatDuration(seconds: number | null | undefined): string {
  if (seconds === null || seconds === undefined) return '—';
  if (seconds < 60) return `${seconds}s`;
  const mins = Math.floor(seconds / 60);
  const rem = seconds % 60;
  return `${mins}m ${rem}s (${seconds}s)`;
}

function cellToneClass(execution: TaskExecution, selected: boolean): string {
  if (selected) return 'border-accent bg-surface-selected ring-1 ring-accent';
  if (execution === 'FAILED' || execution === 'ABORTED') return 'tone-failed hover:brightness-95';
  if (execution === 'CACHED') return 'tone-cached hover:brightness-95';
  if (execution === 'SUCCEEDED') return 'tone-published hover:brightness-95';
  if (execution === 'RUNNING') return 'tone-running hover:brightness-95';
  if (execution === 'INTERRUPTED') return 'tone-reconciling hover:brightness-95';
  return 'border-border-hairline bg-surface hover:border-border-strong hover:bg-surface-inset/50';
}

export function EvidenceWorkbench({ initialRun }: { initialRun: RunRecord }) {
  const runQuery = useQuery({
    queryKey: ['run', initialRun.run_id],
    queryFn: () => getRun(initialRun.run_id),
    initialData: { run: initialRun },
    refetchInterval: (query) =>
      query.state.data && ['validating', 'queued', 'running', 'cancelling', 'reconciling', 'verifying', 'publishing'].includes(query.state.data.run.state)
        ? 3_000
        : false,
  });
  const run = runQuery.data.run;
  const planes = readRunPlanes(run);
  const reportedAttempts = (runQuery.data as ExtendedRunResponse).attempts;
  const defaultAttemptId = run.active_attempt_id ?? planes.lastAttemptId ?? run.parent_attempt_id ?? '';
  const [pinnedAttemptId, setPinnedAttemptId] = useState(defaultAttemptId);
  const [search, setSearch] = useSearchParams();
  const requestedAttempt = search.get('attempt');
  const taskKey = search.get('task');
  // Only the Run and a resolved default lookup can supply attempt options.
  const attempts = [...new Set([
    run.active_attempt_id, planes.lastAttemptId, run.parent_attempt_id,
    ...(reportedAttempts ?? []).map(item => item.attempt_id),
    requestedAttempt === null || (!defaultAttemptId && !reportedAttempts) ? pinnedAttemptId : null,
  ].filter((id): id is string => typeof id === 'string' && publicId.test(id)))];
  const malformedLink = search.getAll('attempt').length > 1 || search.getAll('task').length > 1 ||
    (requestedAttempt !== null && !publicId.test(requestedAttempt)) ||
    (taskKey !== null && (!requestedAttempt || !publicId.test(taskKey)));
  const invalidLink = malformedLink || (requestedAttempt !== null && !attempts.includes(requestedAttempt));
  const attemptId = invalidLink ? '' : requestedAttempt ?? (pinnedAttemptId || defaultAttemptId);
  const [execution, setExecution] = useState<TaskExecution | 'ALL'>('ALL');
  const [unassignedOnly, setUnassignedOnly] = useState(false);
  const [filteredOnly, setFilteredOnly] = useState(false);
  const [taskMissing, setTaskMissing] = useState(false);
  const [openLog, setOpenLog] = useState<string>();
  const [resumeTarget, setResumeTarget] = useState<ResumeTarget | null>(null);
  const [cancelTarget, setCancelTarget] = useState<RunRecord | null>(null);
  const startedInConfirmation = useRef(false);
  const terminal = ['succeeded', 'failed', 'cancelled'].includes(run.state);
  const cancelTargetChanged = cancelTarget && (
    cancelTarget.run_id !== run.run_id || cancelTarget.revision !== run.revision ||
    cancelTarget.active_attempt_id !== run.active_attempt_id || cancelTarget.state !== run.state
  );
  const [actionError, setActionError] = useState<string | null>(null);
  const [cancelError, setCancelError] = useState<string | null>(null);
  const queryClient = useQueryClient();
  const { setGrant } = useAgentContext();

  useEffect(() => {
    if (resumeTarget && !sameResumeTarget(resumeTarget, run)) {
      setResumeTarget(null);
      setActionError(resumeChanged);
    }
  }, [resumeTarget, run]);

  const failedBeforeStart = run.state === 'failed' && !defaultAttemptId && reportedAttempts?.length === 0;
  const preAttemptState = ['created', 'validating', 'planned'].includes(run.state) || failedBeforeStart;
  const evidenceEnabled = !invalidLink && (Boolean(attemptId) || !preAttemptState);

  const evidenceScope = (id: string) => ['task-evidence', run.run_id, id, id === defaultAttemptId ? run.revision : null];
  const evidence = useInfiniteQuery({
    queryKey: [...evidenceScope(attemptId), execution],
    initialPageParam: undefined as string | undefined,
    queryFn: async ({ queryKey, pageParam }) => {
      // Leave reads alive across filter switches, but stop a refetch cancelled between pages.
      const pending = queryClient.getQueryState(queryKey);
      if (pending?.fetchStatus !== 'fetching') throw new CancelledError();
      const page = await readEvidencePage(run.run_id, attemptId, execution, pageParam);
      // A superseded page must neither supply the next cursor nor withdraw newer evidence.
      if (pending !== queryClient.getQueryState(queryKey)) throw new CancelledError();
      if (page.loss) {
        const scope = { queryKey: evidenceScope(page.attempt_id) };
        // Replace the whole chain, including this continuation and any filter now on screen.
        void queryClient.cancelQueries(scope);
        queryClient.setQueriesData(scope, { pages: [page], pageParams: [undefined] });
        if (page.loss === 'unavailable' || page.loss === 'trace_unavailable') {
          // An initial lookup and the resolved attempt have separate queries even for the same filter.
          queryClient.removeQueries({
            ...scope, type: 'inactive',
            predicate: query => page.attempt_id !== attemptId || query.queryKey.at(-1) !== execution,
          });
        } else {
          // Keep the reason visible while a revisited filter checks again from page one.
          void queryClient.invalidateQueries({ ...scope, refetchType: 'none' });
        }
        queryClient.removeQueries({ queryKey: ['run-log', run.run_id, page.attempt_id] });
      }
      return page;
    },
    getNextPageParam: page => page.next_cursor || undefined,
    enabled: evidenceEnabled,
  });

  const loss = evidence.data?.pages.at(-1)?.loss;
  const accessDenied = loss === 'denied';
  const attemptGone = loss === 'gone';
  const status = evidence.failureReason instanceof ApiError ? evidence.failureReason.status : undefined;
  const retryPage = evidence.isFetchNextPageError && (!status || status >= 500);
  const requestError = evidence.isError && !retryPage;
  const unavailable = Boolean(loss) || requestError;
  const waitingForEvidence =
    loss === 'trace_unavailable' &&
    !evidence.isError &&
    Boolean(run.active_attempt_id) &&
    attemptId === run.active_attempt_id &&
    ['queued', 'running', 'cancelling', 'reconciling'].includes(run.state);
  const moreAvailable = evidence.hasNextPage;
  // A refetch retains the previous pages in Query. Only pagination can keep them on screen.
  const loadingTasks = evidence.isPending || evidence.isRefetching;
  const pages = !evidenceEnabled || unavailable || loadingTasks ? undefined : evidence.data?.pages;

  const resolvedAttempt = defaultAttemptId || (!attemptId && !invalidLink && evidence.data?.pages[0]?.attempt_id);
  useEffect(() => {
    if (!pinnedAttemptId && resolvedAttempt) setPinnedAttemptId(resolvedAttempt);
  }, [pinnedAttemptId, resolvedAttempt]);

  useEffect(() => {
    setExecution('ALL');
    setUnassignedOnly(false);
    setFilteredOnly(false);
  }, [attemptId]);

  useEffect(() => {
    void queryClient.invalidateQueries({ queryKey: ['runs'] });
  }, [queryClient, run.run_id, run.state]);

  const allItems = useMemo(() => pages?.flatMap((page) => page.items) ?? [], [pages]);
  // Show a count only from a complete, unfiltered read of a confirmed non-empty Attempt.
  const failedCount =
    pages &&
    !moreAvailable &&
    execution === 'ALL' &&
    Boolean(attemptId) &&
    pages.every((page) => page.attempt_id === attemptId)
      ? allItems.filter((item) => item.execution === 'FAILED').length
      : null;
  const items = useMemo(
    () =>
      allItems.filter(
        (item) =>
          (execution === 'ALL' || item.execution === execution) &&
          (!unassignedOnly || item.sample_attribution === 'UNASSIGNED') &&
          (!filteredOnly || item.filtered_upstream),
      ),
    [allItems, execution, unassignedOnly, filteredOnly],
  );
  const selected = taskKey && attemptId
    ? items.find(item => item.attempt_id === attemptId && item.task_key === taskKey)
    : undefined;
  const logKey = selected && `${attemptId}:${selected.task_key}`;
  const unfiltered = execution === 'ALL' && !unassignedOnly && !filteredOnly;
  const lookingForTask = Boolean(taskKey && !selected && pages && moreAvailable && unfiltered);

  function locate(attempt?: string, task?: string) {
    setOpenLog(undefined);
    setTaskMissing(false);
    const target = { view: 'evidence', ...(attempt && { attempt }), ...(task && { task }) };
    setSearch(target, { replace: true, flushSync: true });
  }

  useEffect(() => {
    setTaskMissing(false);
  }, [attemptId, execution, unassignedOnly, filteredOnly, pages]);

  // Keep the link across pending revisions and pagination. Retire a disproved
  // target so the same key cannot silently reopen on a later revision.
  const discardTask = taskKey && !selected && !malformedLink && !lookingForTask &&
    (invalidLink || unavailable || !loadingTasks);
  const completeMiss = Boolean(pages) && !moreAvailable && unfiltered;
  useEffect(() => {
    if (!selected) setOpenLog(undefined);
    if (!discardTask || !requestedAttempt) return;
    setTaskMissing(completeMiss);
    setSearch({ view: 'evidence', attempt: requestedAttempt }, { replace: true });
  }, [selected, discardTask, requestedAttempt, completeMiss, setSearch]);

  useEffect(() => {
    setGrant(accessDenied || attemptGone || invalidLink ? null : { kind: 'evidence', run_id: run.run_id, attempt_id: attemptId || undefined,
      task_key: selected?.task_key });
  }, [run.run_id, attemptId, selected?.task_key, accessDenied, attemptGone, invalidLink, setGrant]);
  useEffect(() => () => setGrant(null), [setGrant]);

  const processes = useMemo(() => [...new Set(items.map((item) => item.process))].sort(), [items]);
  const groups = useMemo(() => {
    const result = new Map<string, { label: string; unassigned: boolean; tasks: TaskEvidenceItem[] }>();
    for (const item of items) {
      const unassigned = item.sample_attribution === 'UNASSIGNED' || !item.sample_id;
      const key = unassigned ? '__UNASSIGNED__' : `sample:${item.sample_id}`;
      const existing = result.get(key);
      if (existing) existing.tasks.push(item);
      else result.set(key, { label: unassigned ? 'UNASSIGNED' : (item.sample_id as string), unassigned, tasks: [item] });
    }
    return result;
  }, [items]);

  const preflight = usePreflight();
  const latestCheck = useLatestPreflight(run.run_id);
  const checking = run.state === 'validating' || (run.state === 'created' && latestCheck?.status === 'pending');
  const ready = run.state === 'planned';
  const checkError = preAttemptState && latestCheck?.error
    ? runActionError(latestCheck.error, ready ? null : 'Could not confirm readiness. Check the run status before retrying.') : null;
  const action = useMutation({
    retry: false,
    networkMode: 'always',
    mutationFn: ({ mode, target }: StartAction) =>
      startRun(target.run_id, {
        schema_version: 'run-start-v1',
        mode,
        expected_run_revision: target.revision,
        operation_key: crypto.randomUUID(),
        parent_attempt_id: mode === 'resume' ? target.parent_attempt_id : null,
        cache_envelope_sha256: mode === 'resume' ? target.cache_envelope_sha256 : null,
      }),
    onMutate: clearActionError,
    onSettled: async (_data, error, { mode, target }) => {
      const queryKey = ['run', target.run_id];
      if (error && mode === 'resume') {
        setActionError(error instanceof ApiError && error.status === 409 && error.code === 'REVISION_CONFLICT'
          ? `409 REVISION_CONFLICT · ${resumeChanged}`
          : runActionError(error, 'Could not confirm resume. Check the latest run status.'));
      }
      await queryClient.invalidateQueries({ queryKey });
      if (error && mode === 'initial') {
        // A lost reply can still leave a queued run. Keep explicit server errors.
        const refreshed = queryClient.getQueryData<ExtendedRunResponse>(queryKey);
        const fallback = refreshed && refreshed.run.state !== 'planned'
          ? null : 'Could not confirm the start. Check the run status before retrying.';
        setActionError(runActionError(error, fallback));
      }
    },
  });
  const cancel = useMutation({
    retry: false,
    networkMode: 'always',
    mutationFn: (target: RunRecord) => cancelRun(target.run_id, {
      expected_run_revision: target.revision, reason: 'Researcher confirmed cancellation in Run Console.',
    }),
    onMutate: clearActionError,
    // Show the error now, but keep the controls pending until the run refresh finishes.
    onError: (error) => setCancelError(cancellationError(error)),
    onSettled: (_data, _error, target) => queryClient.invalidateQueries({ queryKey: ['run', target.run_id] }),
  });
  const cancelLabel = cancel.isPending ? (cancelError ? 'Refreshing run…' : 'Requesting cancellation…') : 'Cancel';

  function clearActionError() {
    setActionError(null);
    setCancelError(null);
  }

  function confirmResume(target: ResumeTarget) {
    setResumeTarget(null);
    // A read may already be in the query cache before React renders it.
    const latest = queryClient.getQueryData<ExtendedRunResponse>(['run', target.run_id]);
    if (!sameResumeTarget(target, latest?.run)) {
      setActionError(resumeChanged);
      return;
    }
    action.mutate({ mode: 'resume', target });
  }

  // React capture includes the dialog portal. A double-click can cross it in
  // either direction, and native selects open on mousedown before click.
  function guardConfirmationClick(event: MouseEvent) {
    const open = cancelTarget !== null || resumeTarget !== null;
    if (event.detail <= 1) {
      startedInConfirmation.current = open;
    } else if (open || startedInConfirmation.current) {
      event.preventDefault();
      event.stopPropagation();
    }
  }

  const loadMore = moreAvailable && (
    <Button size="sm" disabled={evidence.fetchStatus !== 'idle'}
      onClick={() => void evidence.fetchNextPage({ cancelRefetch: false })}>
      {evidence.isFetchingNextPage ? 'Loading more…' : 'Load more evidence'}
    </Button>
  );

  let guidance;
  if (checking) guidance = 'Checking readiness. Computation has not started.';
  else if (run.state === 'created') guidance = 'Run saved. Check readiness before starting computation.';
  else if (ready) guidance = action.isPending ? 'Requesting start…' : 'Ready to start. Computation won’t begin until you select Start run.';
  else if (action.isPending && action.variables.mode === 'resume') guidance = actionError ? 'Refreshing run…' : 'Requesting resume…';
  else if (failedBeforeStart) guidance = 'Computation never started. Resolve the issue and prepare a new run from your draft.';

  return (
    <div className="space-y-3" data-testid="evidence-workbench"
      onMouseDownCapture={guardConfirmationClick} onClickCapture={guardConfirmationClick}>
      <section aria-label="Run status" className="space-y-3 rounded-xl bg-surface-inset p-4">
        <div className="flex flex-wrap items-center justify-between gap-3">
          <div role="status" className="space-y-1">
            <div className="flex flex-wrap items-center gap-x-3 gap-y-1">
              <RunStatusPill run={run} checking={checking} showRevision />
            </div>
            {guidance && <p id="run-guidance" className="text-sm">{guidance}</p>}
          </div>
          <div className="flex flex-wrap gap-2">
            {run.state === 'created' && !checking && (
              <Button variant="primary" size="sm" aria-describedby="run-guidance" disabled={runQuery.isFetching || preflight.isPending || cancel.isPending}
                onClick={() => { clearActionError(); preflight.mutate(run); }}>
                Check readiness
              </Button>
            )}
            {ready && (
              <Button variant="primary" size="sm" aria-describedby="run-guidance" disabled={action.isPending || cancel.isPending}
                onClick={() => action.mutate({ mode: 'initial', target: run })}>
                <Play aria-hidden size={14} /> {action.isPending ? 'Starting…' : 'Start run'}
              </Button>
            )}
            {hasResumeTarget(run) && (
              <Button size="sm" disabled={action.isPending || cancel.isPending} onClick={() => setResumeTarget(run)}>
                <RotateCcw aria-hidden size={14} /> Resume same Run
              </Button>
            )}
            {!terminal && (
              <Button size="sm" variant="danger" disabled={cancel.isPending} onClick={() => setCancelTarget(run)}>
                <Square aria-hidden size={13} /> {cancelLabel}
              </Button>
            )}
          </div>
        </div>
        {actionError && <p role="alert" className="notice notice-error m-0">{actionError}</p>}
        {cancelError && !terminal && run.state !== 'cancelling' && (
          <p role="alert" className="notice notice-error m-0">{cancelError}</p>
        )}
        <details className="text-xs text-ink-muted" open={(run.state === 'failed' && !failedBeforeStart) || run.state === 'cancelled'}>
          <summary>Attempts, cache and publication</summary>
          <dl className="mt-3 grid gap-3 md:grid-cols-2 [&_dd]:mt-1 [&_dd]:font-mono [&_dd]:text-ink">
            <div><dt>Active attempt</dt><dd>{run.active_attempt_id ?? 'None'}</dd></div>
            <div><dt>Last attempt</dt><dd>{planes.lastAttemptId ?? 'None reported'}</dd></div>
            <div><dt>Cache</dt><dd>{planes.cacheState ?? 'Not reported'} {run.cache_envelope_sha256 && <DigestCopy value={run.cache_envelope_sha256} label="Cache envelope" />}</dd></div>
            <div><dt>Isolation and cleanup</dt><dd>{run.isolation_level} · {run.cleanup_scope}</dd></div>
            <div><dt>Current generation</dt><dd>{planes.currentGenerationId ?? 'None reported'}</dd></div>
            {!run.resume_eligible && run.resume_reasons.length > 0 && (
              <div><dt>Resume unavailable</dt><dd>{run.resume_reasons.join(' · ')}</dd></div>
            )}
          </dl>
        </details>
      </section>

      {checkError && <p role="alert" className="notice notice-error m-0">{checkError}</p>}

      {invalidLink ? (
        <div role="alert" className="notice notice-error">
          This attempt or task link is invalid for this run.{' '}
          <Button size="sm" onClick={() => locate()}>Clear link</Button>
        </div>
      ) : !evidenceEnabled ? (
        !failedBeforeStart && <p className="py-2 text-sm text-ink-muted">Tasks and logs will appear when computation starts.</p>
      ) : (
      <section className="min-w-0 space-y-3 pt-4">
        <div className="flex flex-wrap items-center justify-between gap-3">
          <div>
            <h2 className="text-lg font-semibold tracking-tight">Tasks</h2>
            {!unavailable && <p className="mt-1 text-xs text-ink-muted">Select a task to inspect its status and logs.</p>}
          </div>
          <label className="flex min-w-0 max-w-full items-center gap-2 text-xs font-medium text-ink-muted">
            <span>Attempt</span>
            <select
              className="input min-w-0 flex-1 font-mono text-xs sm:w-72"
              aria-label="Attempt"
              value={attemptId}
              onChange={(event) => locate(event.target.value)}
            >
              {!attemptId && <option value="" disabled>Select…</option>}
              {attempts.map((id) => (
                <option key={id} value={id}>
                  {id}
                  {id === run.active_attempt_id ? ' (active)' : id === planes.lastAttemptId ? ' (last)' : id === run.parent_attempt_id ? ' (parent)' : ''}
                </option>
              ))}
            </select>
          </label>
        </div>

        <div role="group" aria-label="Task filters" className="flex flex-wrap items-center gap-1.5">
          <Button size="sm" variant={execution === 'ALL' ? 'primary' : 'secondary'} aria-pressed={execution === 'ALL'} onClick={() => setExecution('ALL')}>
            All tasks
          </Button>
          <Button size="sm" variant={execution === 'FAILED' ? 'primary' : 'secondary'} aria-pressed={execution === 'FAILED'} onClick={() => setExecution('FAILED')}>
            {failedCount !== null && failedCount > 0 && (
              <StatusGlyph status="FAILED" className={execution === 'FAILED' ? undefined : statusTone('FAILED')} />
            )}
            {failedCount === null ? 'Show failed' : `Failed (${failedCount})`}
          </Button>
          <select className="input h-8 w-36 text-xs" aria-label="Execution status" value={execution}
            onChange={event => setExecution(event.target.value as TaskExecution | 'ALL')}>
            {executions.map(value => <option key={value} value={value}>{value === 'ALL' ? 'All statuses' : value}</option>)}
          </select>
          <Button size="sm" variant={unassignedOnly ? 'primary' : 'ghost'} aria-pressed={unassignedOnly} onClick={() => setUnassignedOnly(!unassignedOnly)}>
            <StatusGlyph status="PENDING" className={unassignedOnly ? undefined : 'text-status-unassigned'} /> Unassigned
          </Button>
          <Button size="sm" variant={filteredOnly ? 'primary' : 'ghost'} aria-pressed={filteredOnly} onClick={() => setFilteredOnly(!filteredOnly)}>
            <StatusGlyph status="FILTERED" className={filteredOnly ? undefined : 'text-status-filtered'} /> Explicit filtered
          </Button>
        </div>

        {loadingTasks && !unavailable && (
          <div role="status" className="space-y-2 p-4">
            <div className="skeleton-bar w-64" />
            <div className="skeleton-bar h-24 w-full" />
            <p className="m-0 text-xs text-ink-muted">Loading tasks…</p>
            {loadMore}
          </div>
        )}

        {waitingForEvidence ? (
          <p role="status" className="notice m-0">
            Waiting for task report. Task evidence will appear once the active attempt finishes.
          </p>
        ) : unavailable && (
          <p role="alert" className="notice notice-error m-3">
            {accessDenied ? 'You don’t have access to task evidence for this attempt.'
              : attemptGone ? 'This attempt is no longer available for this run.'
              : 'Task evidence unavailable for this attempt.'}
          </p>
        )}
        {retryPage && <p role="alert" className="notice notice-error">Couldn’t load the next page. Select Load more evidence to try again.</p>}

        {lookingForTask && (
          <p role="status" className="text-sm [overflow-wrap:anywhere]">
            Task <code>{taskKey}</code> isn’t on the pages loaded so far. Load more evidence to continue looking.{' '}
            <Button size="sm" variant="ghost" onClick={() => locate(attemptId)}>Stop looking</Button>
          </p>
        )}
        {taskMissing && (
          <p role="status" className="text-sm">The selected task was not found in this attempt.</p>
        )}

        {pages && (
          <div className={`panel grid min-w-0 overflow-hidden ${selected ? 'xl:grid-cols-[minmax(0,1fr)_22rem]' : ''}`}>
            <div className="flex min-w-0 flex-col">
              <div className="max-h-[34rem] overflow-auto">
                <table className="data-table min-w-max">
                  <thead className="sticky top-0 z-20">
                    <tr>
                      <th className="sticky left-0 z-30 border-r border-border-hairline bg-surface-inset">Sample / Process</th>
                      {processes.map((process) => (
                        <th key={process} className="font-mono">{process}</th>
                      ))}
                    </tr>
                  </thead>
                  <tbody>
                    {[...groups.entries()].map(([key, group]) => (
                      <tr key={key}>
                        <th className="sticky left-0 z-10 border-r border-border-hairline bg-surface text-ink">
                          {group.unassigned ? (
                            <span className="inline-flex items-center gap-1.5 font-mono text-xs">
                              <StatusGlyph status="PENDING" className="text-status-unassigned" />
                              <span>UNASSIGNED</span>
                            </span>
                          ) : (
                            <SampleIdentity sampleId={group.label} />
                          )}
                          <span className="mt-0.5 block font-mono text-[10px] font-normal text-ink-muted">
                            {group.unassigned ? null : group.tasks[0]?.sample_attribution}
                          </span>
                        </th>
                        {processes.map((process) => {
                          const tasks = group.tasks.filter(item => item.process === process);
                          return (
                            <td key={process}>
                              {tasks.length > 0 ? tasks.map(task => (
                                <button key={task.task_key}
                                  type="button"
                                  disabled={!attemptId}
                                  className={`flex min-w-28 items-center justify-between gap-1.5 rounded border px-2 py-1 text-left font-mono text-[11px] font-medium transition-colors ${cellToneClass(task.execution, selected?.task_key === task.task_key)}`}
                                  onClick={() => locate(attemptId, task.task_key)}
                                  aria-label={`${group.label} ${process} ${task.execution}${task.filtered_upstream ? ', explicit filtered upstream' : ''}`}
                                >
                                  <span className="inline-flex items-center gap-1.5">
                                    <StatusGlyph status={task.execution} className={statusTone(task.execution)} />
                                    <span className={statusTone(task.execution)}>{task.execution}</span>
                                  </span>
                                  {task.filtered_upstream && (
                                    <span title="Explicit filtered upstream evidence">
                                      <StatusGlyph status="FILTERED" className="text-status-filtered" />
                                    </span>
                                  )}
                                </button>
                              )) : (
                                <span className="inline-flex items-center gap-1 font-mono text-[11px] text-status-unassigned" title="No task evidence; not inferred filtered">
                                  <StatusGlyph status="UNKNOWN" />
                                  <span>UNKNOWN</span>
                                </span>
                              )}
                            </td>
                          );
                        })}
                      </tr>
                    ))}
                  </tbody>
                </table>
                {items.length === 0 && (
                  <div role="status" className="empty-state m-4">
                    <p className="m-0 font-medium text-ink">
                      {moreAvailable ? 'No matches in the tasks loaded so far.' : 'No evidence matches these filters.'}
                    </p>
                    <p className="m-0 text-xs">
                      {moreAvailable ? 'Load more evidence to check the next page.' : 'Missing rows are never inferred as filtered.'}
                    </p>
                  </div>
                )}
              </div>
              <div className="flex flex-wrap items-center justify-between gap-2 border-t border-border-hairline bg-surface-inset/35 px-3 py-2 text-xs text-ink-muted">
                <span className="metric">
                  {items.length} of {allItems.length} loaded tasks{moreAvailable ? ' · more available' : ''}
                </span>
                {loadMore}
              </div>
            </div>

            {selected && (
              <aside className="min-w-0 border-t border-border-hairline bg-surface-inset/30 p-4 xl:border-l xl:border-t-0" aria-label="Task Inspector">
                <div className="mb-3 flex items-center justify-between gap-2">
                  <h3 className="font-semibold">{selected.process}</h3>
                  <Button variant="ghost" size="icon" aria-label="Close task inspector" onClick={() => locate(attemptId)}>
                    <X size={15} aria-hidden />
                  </Button>
                </div>
                <div className="space-y-3">
                  <div className="flex flex-wrap items-center gap-2">
                    <span className={`inline-flex items-center rounded border px-2 py-0.5 ${
                      selected.execution === 'FAILED' || selected.execution === 'ABORTED' ? 'tone-failed' : selected.execution === 'CACHED' ? 'tone-cached' : selected.execution === 'SUCCEEDED' ? 'tone-published' : 'border-border-hairline bg-surface'
                    }`}>
                      <StatusPill status={selected.execution} />
                    </span>
                    {selected.filtered_upstream && (
                      <span className="inline-flex items-center rounded border px-2 py-0.5 tone-filtered">
                        <StatusPill status="FILTERED" />
                      </span>
                    )}
                  </div>
                  <dl className="m-0 divide-y divide-border-hairline rounded-md border border-border-hairline bg-surface text-xs">
                    <div className="px-2.5 py-2">
                      <dt className="text-[11px] text-ink-muted">Process / task key</dt>
                      <dd className="mt-0.5 metric break-all text-ink">
                        <strong>{selected.process}</strong>
                        <span className="block text-ink-muted">{selected.task_key}</span>
                      </dd>
                    </div>
                    <div className="px-2.5 py-2">
                      <dt className="text-[11px] text-ink-muted">Attribution</dt>
                      <dd className="mt-0.5 font-mono text-ink">{selected.sample_attribution} · {selected.sample_id ?? 'null (not guessed)'}</dd>
                    </div>
                    <div className="flex items-center justify-between px-2.5 py-2">
                      <dt className="text-[11px] text-ink-muted">Exit status</dt>
                      <dd className={`metric font-semibold ${selected.exit_status && selected.exit_status !== 0 ? 'text-status-failed' : 'text-ink'}`}>
                        {selected.exit_status ?? '—'}
                      </dd>
                    </div>
                    <div className="px-2.5 py-2">
                      <dt className="text-[11px] text-ink-muted">Attempt / task hash</dt>
                      <dd className="mt-1 space-y-1">
                        <div className="metric break-all text-ink">{selected.attempt_id}</div>
                        {selected.task_hash ? <DigestCopy value={selected.task_hash} label="Task hash" /> : <span className="metric text-ink-muted">—</span>}
                      </dd>
                    </div>
                    <div className="px-2.5 py-2">
                      <dt className="text-[11px] text-ink-muted">Started / duration</dt>
                      <dd className="mt-0.5 metric text-ink">
                        {selected.started_at ?? '—'}
                        <span className="block text-ink-muted">{formatDuration(selected.duration_seconds)}</span>
                      </dd>
                    </div>
                  </dl>
                  <Button className="w-full" variant="primary" onClick={() => setOpenLog(logKey)}>
                    {selected.log_artifact_id ? '.command.err · Open Full Log' : 'Open Attempt Logs'}
                  </Button>
                </div>
              </aside>
            )}
          </div>
        )}
      </section>
      )}

      {resumeTarget && (
        <Dialog open onOpenChange={() => setResumeTarget(null)}>
          <DialogContent>
            <DialogTitle>Resume the same Run with -resume</DialogTitle>
            <DialogDescription className="mt-2 text-sm text-ink-muted">
              The server selected this parent attempt. It will recheck the revision, cache and cleanup before continuing the same Run.
            </DialogDescription>
            <dl className="code-box mt-3 space-y-1.5">
              <div><dt className="text-[11px] text-ink-muted">Run</dt><dd className="m-0">{resumeTarget.run_id} · <span>Revision {resumeTarget.revision}</span></dd></div>
              <div><dt className="text-[11px] text-ink-muted">Parent Attempt</dt><dd className="m-0">{resumeTarget.parent_attempt_id}</dd></div>
              <div><dt className="text-[11px] text-ink-muted">Cache envelope</dt><dd className="m-0">{resumeTarget.cache_envelope_sha256}</dd></div>
              <div><dt className="text-[11px] text-ink-muted">Cleanup</dt><dd className="m-0">{resumeTarget.isolation_level} · {resumeTarget.cleanup_scope}</dd></div>
            </dl>
            <div className="mt-4 flex justify-end gap-2">
              <Button onClick={() => setResumeTarget(null)}>Cancel</Button>
              <Button variant="primary" disabled={action.isPending} onClick={() => confirmResume(resumeTarget)}>Confirm controlled resume</Button>
            </div>
          </DialogContent>
        </Dialog>
      )}

      {cancelTarget && (
        <Dialog open onOpenChange={() => setCancelTarget(null)}>
          {/* Refocus the remaining action if polling removes the focused confirmation. */}
          <DialogContent key={cancelTargetChanged ? 'review' : 'confirm'}>
            <DialogTitle className="flex items-center gap-2 text-status-failed">
              <AlertOctagon aria-hidden="true" size={18} />
              <span>Request Run cancellation</span>
            </DialogTitle>
            {cancelTargetChanged ? (
              <p role="alert" className="notice notice-error mt-3">The run changed. Review the latest status and active attempt, then select Cancel again if needed.</p>
            ) : (
              <DialogDescription className="mt-2 text-sm text-ink-muted">
                <p className="mb-2 break-all">Revision {cancelTarget.revision} · Active attempt {cancelTarget.active_attempt_id ?? 'None'}</p>
                Cancellation is final only when the server reports the run as cancelled.
              </DialogDescription>
            )}
            <div className="mt-4 flex justify-end gap-2">
              <Button onClick={() => setCancelTarget(null)}>{cancelTargetChanged ? 'Review run' : 'Keep running'}</Button>
              {!cancelTargetChanged && (
                <Button variant="dangerSolid" disabled={cancel.isPending} onClick={() => {
                  setCancelTarget(null);
                  cancel.mutate(cancelTarget);
                }}>Confirm cancellation</Button>
              )}
            </div>
          </DialogContent>
        </Dialog>
      )}

      {openLog && openLog === logKey && selected && (
        <LogReader
          key={logKey}
          runId={run.run_id}
          attemptId={attemptId}
          taskKey={selected.task_key}
          artifactId={selected.log_artifact_id}
          onClose={() => setOpenLog(undefined)}
        />
      )}
    </div>
  );
}
