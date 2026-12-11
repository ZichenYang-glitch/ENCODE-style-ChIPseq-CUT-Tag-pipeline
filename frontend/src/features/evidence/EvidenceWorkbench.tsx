import { useEffect, useMemo, useState } from 'react';
import { useInfiniteQuery, useMutation, useQuery, useQueryClient } from '@tanstack/react-query';
import { AlertOctagon, Database, FolderArchive, HardDrive, RotateCcw, Square } from 'lucide-react';
import { cancelRun, getRun, getRunTaskEvidence, startRun, triggerPreflight } from '../../api/generated/runs/runs';
import type { RunRecord, TaskEvidenceItem, TaskExecution } from '../../api/generated/models';
import { ApiError } from '../../api/fetcher';
import { runStateToStatus, StatusGlyph, StatusPill, statusTone, type ScientificStatus } from '../../components/scientific/StatusPill';
import { DigestCopy } from '../../components/scientific/DigestCopy';
import { SampleIdentity } from '../../components/SampleIdentity';
import { Button } from '../../components/ui/button';
import { Dialog, DialogContent, DialogDescription, DialogTitle } from '../../components/ui/dialog';
import { useAgentContext } from '../../app/agent-context';
import { LogReader } from './LogReader';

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

function readRunPlanes(run: RunRecord) {
  const ext = run as ExtendedRunRecord;
  return {
    lastAttemptId: typeof ext.last_attempt_id === 'string' && ext.last_attempt_id ? ext.last_attempt_id : null,
    currentGenerationId: typeof ext.current_generation_id === 'string' && ext.current_generation_id ? ext.current_generation_id : null,
    cacheState: typeof ext.cache_state === 'string' && ext.cache_state ? ext.cache_state : null,
  };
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
  const defaultAttemptId = run.active_attempt_id ?? planes.lastAttemptId ?? run.parent_attempt_id ?? '';
  const [attemptId, setAttemptId] = useState(defaultAttemptId);
  const [execution, setExecution] = useState<TaskExecution | 'ALL'>('ALL');
  const [unassignedOnly, setUnassignedOnly] = useState(false);
  const [filteredOnly, setFilteredOnly] = useState(false);
  const [selected, setSelected] = useState<TaskEvidenceItem | null>(null);
  const [logOpen, setLogOpen] = useState(false);
  const [resumeOpen, setResumeOpen] = useState(false);
  const [cancelOpen, setCancelOpen] = useState(false);
  const [actionError, setActionError] = useState<string | null>(null);
  const queryClient = useQueryClient();
  const { setGrant } = useAgentContext();

  const preAttemptState = ['created', 'validating', 'planned'].includes(run.state);
  const evidenceEnabled = Boolean(attemptId) || !preAttemptState;

  const evidence = useInfiniteQuery({
    queryKey: ['task-evidence', run.run_id, attemptId, execution, attemptId === defaultAttemptId ? run.revision : null],
    initialPageParam: undefined as string | undefined,
    queryFn: ({ pageParam }) =>
      getRunTaskEvidence(run.run_id, {
        attempt_id: attemptId || undefined,
        execution: execution === 'ALL' ? undefined : execution,
        cursor: pageParam,
      }),
    getNextPageParam: (lastPage) => lastPage.next_cursor ?? undefined,
    enabled: evidenceEnabled,
  });

  const serverResolvedAttempt = evidence.data?.pages[0]?.attempt_id || '';
  useEffect(() => {
    if (!attemptId) {
      const next = run.active_attempt_id ?? planes.lastAttemptId ?? run.parent_attempt_id ?? serverResolvedAttempt;
      if (next) setAttemptId(next);
    }
  }, [attemptId, run.active_attempt_id, planes.lastAttemptId, run.parent_attempt_id, serverResolvedAttempt]);

  useEffect(() => {
    setSelected(null);
    setLogOpen(false);
    setExecution('ALL');
    setUnassignedOnly(false);
    setFilteredOnly(false);
  }, [attemptId]);

  useEffect(() => {
    setGrant({ kind: 'evidence', run_id: run.run_id, attempt_id: attemptId || undefined, task_key: selected?.task_key });
  }, [run.run_id, attemptId, selected, setGrant]);
  useEffect(() => () => setGrant(null), [setGrant]);

  const allItems = useMemo(() => evidence.data?.pages.flatMap((page) => page.items) ?? [], [evidence.data]);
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

  const preflight = useMutation({
    mutationFn: () => triggerPreflight(run.run_id, { expected_run_revision: run.revision }),
    onSuccess: async () => { setActionError(null); await queryClient.invalidateQueries({ queryKey: ['run', run.run_id] }); },
    onError: (error) => setActionError(error instanceof ApiError ? `${error.status} ${error.code} · ${error.message}` : 'Preflight failed.'),
  });
  const action = useMutation({
    mutationFn: async (mode: 'initial' | 'resume') =>
      startRun(run.run_id, {
        schema_version: 'run-start-v1',
        mode,
        expected_run_revision: run.revision,
        operation_key: crypto.randomUUID(),
        parent_attempt_id: mode === 'resume' ? attemptId : null,
        cache_envelope_sha256: mode === 'resume' ? run.cache_envelope_sha256 ?? null : null,
      }),
    onSuccess: async () => { setResumeOpen(false); setActionError(null); await queryClient.invalidateQueries({ queryKey: ['run', run.run_id] }); },
    onError: (error) => setActionError(error instanceof ApiError ? `${error.status} ${error.code} · ${error.message}` : 'Start failed.'),
  });
  const cancel = useMutation({
    mutationFn: () => cancelRun(run.run_id, { expected_run_revision: run.revision, reason: 'Researcher confirmed cancellation in Run Console.' }),
    onSuccess: async () => { setCancelOpen(false); setActionError(null); await queryClient.invalidateQueries({ queryKey: ['run', run.run_id] }); },
    onError: (error) =>
      setActionError(
        error instanceof ApiError && error.status === 409
          ? '409 PUBLISH_IN_PROGRESS · publication is active; cancellation was not retried.'
          : 'Cancellation failed; no automatic retry was made.',
      ),
  });

  const responseAttempts = ((runQuery.data as ExtendedRunResponse).attempts ?? [])
    .map((item) => item.attempt_id)
    .filter((value): value is string => typeof value === 'string' && value.length > 0);
  const attempts = [
    ...new Set(
      [run.active_attempt_id, planes.lastAttemptId, run.parent_attempt_id, serverResolvedAttempt, ...responseAttempts].filter(
        (value): value is string => Boolean(value),
      ),
    ),
  ];

  const runStatus: ScientificStatus = runStateToStatus(run.state);

  return (
    <div className="space-y-3" data-testid="evidence-workbench">
      {/* Three-plane control strip */}
      <section className="panel overflow-hidden" aria-label="Three-plane Run status">
        <div className="flex flex-wrap items-center justify-between gap-2 border-b border-border-hairline px-3.5 py-2.5">
          <div className="flex flex-wrap items-center gap-2.5">
            <span className={`inline-flex items-center rounded border px-2 py-0.5 ${
              runStatus === 'FAILED' ? 'tone-failed' : runStatus === 'SUCCEEDED' ? 'tone-published' : runStatus === 'RUNNING' || runStatus === 'PUBLISHING' ? 'tone-running' : runStatus === 'RECONCILING' || runStatus === 'CANCELLED' ? 'tone-reconciling' : 'border-border-hairline bg-surface-inset'
            }`}>
              <StatusPill status={runStatus} label={`Run ${run.state}`} />
            </span>
            <span className="metric-chip">revision={run.revision}</span>
            <span className="text-xs text-ink-muted">
              Cleanup: <strong className="metric text-ink">{run.isolation_level} · {run.cleanup_scope}</strong>
            </span>
          </div>
          <div className="flex flex-wrap gap-2">
            {run.state === 'created' && (
              <Button variant="primary" size="sm" disabled={preflight.isPending} onClick={() => preflight.mutate()}>
                Run Preflight
              </Button>
            )}
            {run.state === 'planned' && (
              <Button variant="primary" size="sm" disabled={action.isPending} onClick={() => action.mutate('initial')}>
                Start initial Attempt
              </Button>
            )}
            <Button size="sm" disabled={!run.resume_eligible} title={run.resume_reasons.join(' · ')} onClick={() => setResumeOpen(true)}>
              <RotateCcw aria-hidden="true" size={14} /> Resume same Run
            </Button>
            <Button size="sm" variant="danger" disabled={['succeeded', 'failed', 'cancelled'].includes(run.state)} onClick={() => setCancelOpen(true)}>
              <Square aria-hidden="true" size={13} /> Cancel
            </Button>
          </div>
        </div>
        <div className="grid divide-y divide-border-hairline bg-surface-inset/35 text-xs md:grid-cols-3 md:divide-x md:divide-y-0">
          <div className="flex items-start gap-2 px-3.5 py-2">
            <HardDrive aria-hidden="true" size={14} className="mt-0.5 shrink-0 text-status-cached" />
            <div className="min-w-0">
              <span className="block text-[11px] font-medium text-ink-muted">Plane 1 · work/ Cache</span>
              <span className="metric text-ink">
                {planes.cacheState ?? (run.resume_eligible ? 'warm · resumable' : 'sealed / inactive')}
                {run.cache_envelope_sha256 ? ` · ${run.cache_envelope_sha256.slice(0, 10)}…` : ''}
              </span>
            </div>
          </div>
          <div className="flex items-start gap-2 px-3.5 py-2">
            <Database aria-hidden="true" size={14} className="mt-0.5 shrink-0 text-status-running" />
            <div className="min-w-0">
              <span className="block text-[11px] font-medium text-ink-muted">Plane 2 · SQLite Control State</span>
              <span className="metric text-ink">
                active={run.active_attempt_id ?? 'none'} · last={planes.lastAttemptId ?? run.active_attempt_id ?? '—'}
              </span>
            </div>
          </div>
          <div className="flex items-start gap-2 px-3.5 py-2">
            <FolderArchive aria-hidden="true" size={14} className="mt-0.5 shrink-0 text-status-published" />
            <div className="min-w-0">
              <span className="block text-[11px] font-medium text-ink-muted">Plane 3 · Immutable generations/&lt;g&gt;/</span>
              <span className="metric text-ink">
                CURRENT={planes.currentGenerationId ?? 'pending publication'}
              </span>
            </div>
          </div>
        </div>
      </section>

      {!run.resume_eligible && run.resume_reasons.length > 0 && (
        <p className="notice m-0">Resume unavailable: <span className="font-mono">{run.resume_reasons.join(' · ')}</span></p>
      )}
      {actionError && <p role="alert" className="notice notice-error m-0">{actionError}</p>}

      <section className="panel overflow-hidden">
        <div className="panel-header">
          <div>
            <h2 className="panel-title">TaskEvidence · independent Attempt projection</h2>
            <p className="m-0 text-xs text-ink-muted">execution ⊥ sample_attribution · no path/command-based sample guessing</p>
          </div>
          <label className="flex items-center gap-2 text-xs font-medium text-ink-muted">
            <span>Attempt</span>
            <select
              className="input inline-flex w-72 font-mono text-xs"
              aria-label="Attempt"
              value={attemptId}
              onChange={(event) => setAttemptId(event.target.value)}
            >
              <option value="">Select…</option>
              {attempts.map((id) => (
                <option key={id} value={id}>
                  {id}
                  {id === run.active_attempt_id ? ' (active)' : id === planes.lastAttemptId ? ' (last)' : id === run.parent_attempt_id ? ' (parent)' : ''}
                </option>
              ))}
            </select>
          </label>
        </div>

        <div className="flex flex-wrap items-center gap-1 border-b border-border-hairline bg-surface-inset/25 px-3 py-2">
          {executions.map((value) => (
            <Button
              key={value}
              size="sm"
              variant={execution === value ? 'primary' : 'ghost'}
              onClick={() => setExecution(value)}
              aria-pressed={execution === value}
            >
              {value === 'ALL' ? (
                'All execution'
              ) : (
                <>
                  <StatusGlyph status={value} className={execution === value ? undefined : statusTone(value)} />
                  <span>{value}</span>
                </>
              )}
            </Button>
          ))}
          <span aria-hidden="true" className="mx-1 h-4 w-px bg-border-hairline" />
          <Button size="sm" variant={unassignedOnly ? 'primary' : 'ghost'} aria-pressed={unassignedOnly} onClick={() => setUnassignedOnly(!unassignedOnly)}>
            <StatusGlyph status="PENDING" className={unassignedOnly ? undefined : 'text-status-unassigned'} /> Unassigned
          </Button>
          <Button size="sm" variant={filteredOnly ? 'primary' : 'ghost'} aria-pressed={filteredOnly} onClick={() => setFilteredOnly(!filteredOnly)}>
            <StatusGlyph status="FILTERED" className={filteredOnly ? undefined : 'text-status-filtered'} /> Explicit filtered
          </Button>
        </div>

        {!evidenceEnabled && (
          <div className="empty-state m-3">
            <p className="m-0 font-medium text-ink">No Attempt started for this Run yet.</p>
            <p className="m-0 text-xs">Trigger Preflight or Start initial Attempt above to capture live TaskEvidence.</p>
          </div>
        )}

        {evidenceEnabled && evidence.isPending && (
          <div role="status" className="space-y-2 p-4">
            <div className="skeleton-bar w-64" />
            <div className="skeleton-bar h-24 w-full" />
            <p className="m-0 text-xs text-ink-muted">Loading selected Attempt evidence; previous Attempt cells are cleared…</p>
          </div>
        )}

        {evidenceEnabled && evidence.isError && (
          <p role="alert" className="notice notice-error m-3">Task evidence unavailable. Run summary is not substituted for task truth.</p>
        )}

        {evidence.data && (
          <div className="grid min-w-0 xl:grid-cols-[minmax(0,1fr)_22rem]">
            <div className="flex min-w-0 flex-col">
              <div className="max-h-[34rem] overflow-auto">
                <table className="data-table min-w-max">
                  <thead className="sticky top-0 z-20">
                    <tr>
                      <th className="sticky left-0 z-30 border-r border-border-strong bg-surface-inset">Sample / Process</th>
                      {processes.map((process) => (
                        <th key={process} className="font-mono">{process}</th>
                      ))}
                    </tr>
                  </thead>
                  <tbody>
                    {[...groups.entries()].map(([key, group]) => (
                      <tr key={key}>
                        <th className="sticky left-0 z-10 border-r border-border-strong bg-surface text-ink">
                          {group.unassigned ? (
                            <span className="inline-flex items-center gap-1.5 font-mono text-xs">
                              <StatusGlyph status="PENDING" className="text-status-unassigned" />
                              <span>UNASSIGNED</span>
                            </span>
                          ) : (
                            <SampleIdentity sampleId={group.label} />
                          )}
                          <span className="mt-0.5 block font-mono text-[10px] font-normal text-ink-muted">
                            {group.unassigned ? 'evidence absent or UNASSIGNED' : group.tasks[0]?.sample_attribution}
                          </span>
                        </th>
                        {processes.map((process) => {
                          const task = group.tasks.find((item) => item.process === process);
                          const isSelected = selected?.task_key === task?.task_key;
                          return (
                            <td key={process}>
                              {task ? (
                                <button
                                  type="button"
                                  className={`flex min-w-28 items-center justify-between gap-1.5 rounded border px-2 py-1 text-left font-mono text-[11px] font-medium transition-colors ${cellToneClass(task.execution, isSelected)}`}
                                  onClick={() => { setSelected(task); setLogOpen(false); }}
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
                              ) : (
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
                  <div className="empty-state m-4">
                    <p className="m-0 font-medium text-ink">No evidence matches these filters.</p>
                    <p className="m-0 text-xs">Missing rows are never inferred as filtered.</p>
                  </div>
                )}
              </div>
              <div className="flex flex-wrap items-center justify-between gap-2 border-t border-border-hairline bg-surface-inset/35 px-3 py-2 text-xs text-ink-muted">
                <span className="metric">
                  {items.length} shown · {allItems.length} loaded{evidence.hasNextPage ? ' · more cursor pages available' : ' · complete'}
                </span>
                {evidence.hasNextPage && (
                  <Button size="sm" disabled={evidence.isFetchingNextPage} onClick={() => void evidence.fetchNextPage()}>
                    {evidence.isFetchingNextPage ? 'Loading more…' : 'Load more evidence'}
                  </Button>
                )}
              </div>
            </div>

            <aside className="border-t border-border-hairline bg-surface-inset/20 p-3.5 xl:border-l xl:border-t-0" aria-label="Task Inspector">
              <div className="mb-3 flex items-center justify-between border-b border-border-hairline pb-2">
                <h3 className="m-0 text-xs font-semibold uppercase tracking-wider text-ink-muted">Task Inspector · first click</h3>
                {selected && <span className="metric-chip">{selected.process}</span>}
              </div>
              {selected ? (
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
                  <Button className="w-full" disabled={!selected.log_artifact_id} variant="primary" onClick={() => setLogOpen(true)}>
                    {selected.log_artifact_id ? '.command.err · Open Full Log' : 'No log artifact'}
                  </Button>
                </div>
              ) : (
                <div className="empty-state">
                  <p className="m-0 text-xs font-medium text-ink">No task cell selected</p>
                  <p className="m-0 text-xs">Select a matrix cell to inspect execution, attribution, exit status and logs.</p>
                </div>
              )}
            </aside>
          </div>
        )}
      </section>

      <Dialog open={resumeOpen} onOpenChange={setResumeOpen}>
        <DialogContent>
          <DialogTitle>Resume the same Run with -resume</DialogTitle>
          <DialogDescription className="mt-2 text-sm text-ink-muted">
            No new Run is created. The server must recheck revision, parent Attempt drain, cache identity and cleanup scope.
          </DialogDescription>
          <dl className="code-box mt-3 space-y-1.5">
            <div><dt className="text-[11px] text-ink-muted">Parent Attempt</dt><dd className="m-0">{attemptId || '—'}</dd></div>
            <div><dt className="text-[11px] text-ink-muted">Cache envelope</dt><dd className="m-0">{run.cache_envelope_sha256 ?? 'null'}</dd></div>
            <div><dt className="text-[11px] text-ink-muted">Cleanup</dt><dd className="m-0">{run.isolation_level} · {run.cleanup_scope}</dd></div>
          </dl>
          <div className="mt-4 flex justify-end gap-2">
            <Button onClick={() => setResumeOpen(false)}>Cancel</Button>
            <Button variant="primary" disabled={action.isPending} onClick={() => action.mutate('resume')}>Confirm controlled resume</Button>
          </div>
        </DialogContent>
      </Dialog>

      <Dialog open={cancelOpen} onOpenChange={setCancelOpen}>
        <DialogContent>
          <DialogTitle className="flex items-center gap-2 text-status-failed">
            <AlertOctagon aria-hidden="true" size={18} />
            <span>Request Run cancellation</span>
          </DialogTitle>
          <DialogDescription className="mt-2 text-sm text-ink-muted">
            A stop signal is not a cancelled terminal state. The UI will keep reconciling until process-tree cleanup is confirmed. If publication is already active, the server returns <code className="metric-chip">409 PUBLISH_IN_PROGRESS</code>.
          </DialogDescription>
          <div className="mt-4 flex justify-end gap-2">
            <Button onClick={() => setCancelOpen(false)}>Keep running</Button>
            <Button variant="dangerSolid" disabled={cancel.isPending} onClick={() => cancel.mutate()}>Confirm cancellation</Button>
          </div>
        </DialogContent>
      </Dialog>

      {logOpen && selected?.log_artifact_id && (
        <LogReader
          key={`${selected.attempt_id || attemptId}:${selected.task_key}`}
          runId={run.run_id}
          attemptId={selected.attempt_id || attemptId}
          taskKey={selected.task_key}
          artifactId={selected.log_artifact_id}
          onClose={() => setLogOpen(false)}
        />
      )}
    </div>
  );
}
