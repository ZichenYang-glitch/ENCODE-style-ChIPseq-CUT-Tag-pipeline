import { useEffect, useMemo, useState } from 'react';
import { useInfiniteQuery, useMutation, useQuery, useQueryClient } from '@tanstack/react-query';
import { AlertOctagon, RotateCcw, Square } from 'lucide-react';
import { cancelRun, getRun, getRunTaskEvidence, startRun, triggerPreflight } from '../../api/generated/runs/runs';
import type { RunRecord, TaskEvidenceItem, TaskExecution } from '../../api/generated/models';
import { ApiError } from '../../api/fetcher';
import { runStateToStatus, StatusGlyph, StatusPill, statusTone } from '../../components/scientific/StatusPill';
import { SampleIdentity } from '../../components/SampleIdentity';
import { Button } from '../../components/ui/button';
import { Dialog, DialogContent, DialogDescription, DialogTitle } from '../../components/ui/dialog';
import { useAgentContext } from '../../app/agent-context';
import { LogReader } from './LogReader';

const executions: (TaskExecution | 'ALL')[] = ['ALL', 'FAILED', 'RUNNING', 'CACHED', 'SUCCEEDED', 'ABORTED', 'INTERRUPTED', 'UNKNOWN', 'PENDING'];

export function EvidenceWorkbench({ initialRun }: { initialRun: RunRecord }) {
  const runQuery = useQuery({
    queryKey: ['run', initialRun.run_id],
    queryFn: () => getRun(initialRun.run_id),
    initialData: { run: initialRun },
    refetchInterval: (query) => query.state.data && ['validating', 'queued', 'running', 'cancelling', 'reconciling', 'verifying', 'publishing'].includes(query.state.data.run.state) ? 3_000 : false,
  });
  const run = runQuery.data.run;
  const [attemptId, setAttemptId] = useState(run.active_attempt_id ?? run.parent_attempt_id ?? '');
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
  const evidence = useInfiniteQuery({
    queryKey: ['task-evidence', run.run_id, attemptId, execution],
    initialPageParam: undefined as string | undefined,
    queryFn: ({ pageParam }) => getRunTaskEvidence(run.run_id, {
      attempt_id: attemptId || undefined,
      execution: execution === 'ALL' ? undefined : execution,
      cursor: pageParam,
    }),
    getNextPageParam: (lastPage) => lastPage.next_cursor ?? undefined,
    enabled: Boolean(attemptId),
  });
  const allItems = useMemo(() => evidence.data?.pages.flatMap((page) => page.items) ?? [], [evidence.data]);
  const items = useMemo(() => allItems.filter((item) =>
    (execution === 'ALL' || item.execution === execution) && (!unassignedOnly || item.sample_attribution === 'UNASSIGNED') && (!filteredOnly || item.filtered_upstream)), [allItems, execution, unassignedOnly, filteredOnly]);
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
    mutationFn: async (mode: 'initial' | 'resume') => startRun(run.run_id, {
      schema_version: 'run-start-v1', mode, expected_run_revision: run.revision,
      operation_key: crypto.randomUUID(), parent_attempt_id: mode === 'resume' ? attemptId : null,
      cache_envelope_sha256: mode === 'resume' ? run.cache_envelope_sha256 ?? null : null,
    }),
    onSuccess: async () => { setResumeOpen(false); setActionError(null); await queryClient.invalidateQueries({ queryKey: ['run', run.run_id] }); },
    onError: (error) => setActionError(error instanceof ApiError ? `${error.status} ${error.code} · ${error.message}` : 'Start failed.'),
  });
  const cancel = useMutation({
    mutationFn: () => cancelRun(run.run_id, { expected_run_revision: run.revision, reason: 'Researcher confirmed cancellation in Run Console.' }),
    onSuccess: async () => { setCancelOpen(false); setActionError(null); await queryClient.invalidateQueries({ queryKey: ['run', run.run_id] }); },
    onError: (error) => setActionError(error instanceof ApiError && error.status === 409 ? '409 PUBLISH_IN_PROGRESS · publication is active; cancellation was not retried.' : 'Cancellation failed; no automatic retry was made.'),
  });
  const attempts = [...new Set([run.active_attempt_id, run.parent_attempt_id, evidence.data?.pages[0]?.attempt_id].filter((value): value is string => Boolean(value)))];
  return (
    <div className="space-y-3" data-testid="evidence-workbench">
      <section className="panel flex flex-wrap items-center justify-between gap-2 p-3">
        <div className="flex flex-wrap items-center gap-3"><StatusPill status={runStateToStatus(run.state)} label={`Run ${run.state}`} /><span className="metric text-xs">revision={run.revision}</span><span className="text-xs text-ink-muted">Cleanup: <strong className="metric">{run.isolation_level} · {run.cleanup_scope}</strong></span></div>
        <div className="flex gap-2">
          {run.state === 'created' && <Button variant="primary" disabled={preflight.isPending} onClick={() => preflight.mutate()}>Run Preflight</Button>}
          {run.state === 'planned' && <Button variant="primary" disabled={action.isPending} onClick={() => action.mutate('initial')}>Start initial Attempt</Button>}
          <Button disabled={!run.resume_eligible} title={run.resume_reasons.join(' · ')} onClick={() => setResumeOpen(true)}><RotateCcw aria-hidden="true" size={14} /> Resume same Run</Button>
          <Button variant="danger" disabled={['succeeded', 'failed', 'cancelled'].includes(run.state)} onClick={() => setCancelOpen(true)}><Square aria-hidden="true" size={13} /> Cancel</Button>
        </div>
      </section>
      {!run.resume_eligible && run.resume_reasons.length > 0 && <p className="notice">Resume unavailable: {run.resume_reasons.join(' · ')}</p>}
      {actionError && <p role="alert" className="notice notice-error">{actionError}</p>}
      <section className="panel">
        <div className="panel-header"><div><h2 className="panel-title">TaskEvidence · independent Attempt projection</h2><p className="m-0 text-xs text-ink-muted">execution ⊥ sample_attribution · no path/command-based sample guessing</p></div><label className="text-xs">Attempt <select className="input ml-2 inline-flex w-48" aria-label="Attempt" value={attemptId} onChange={(event) => setAttemptId(event.target.value)}><option value="">Select…</option>{attempts.map((id) => <option key={id}>{id}</option>)}</select></label></div>
        <div className="flex flex-wrap gap-1 border-b border-border-hairline p-2">
          {executions.map((value) => (
            <Button key={value} size="sm" variant={execution === value ? 'primary' : 'ghost'} onClick={() => setExecution(value)} aria-pressed={execution === value}>
              {value === 'ALL' ? 'All execution' : <><StatusGlyph status={value} className={execution === value ? undefined : statusTone(value)} /><span>{value}</span></>}
            </Button>
          ))}
          <Button size="sm" variant={unassignedOnly ? 'primary' : 'ghost'} aria-pressed={unassignedOnly} onClick={() => setUnassignedOnly(!unassignedOnly)}>
            <StatusGlyph status="PENDING" className={unassignedOnly ? undefined : 'text-status-unassigned'} /> Unassigned
          </Button>
          <Button size="sm" variant={filteredOnly ? 'primary' : 'ghost'} aria-pressed={filteredOnly} onClick={() => setFilteredOnly(!filteredOnly)}>
            <StatusGlyph status="FILTERED" className={filteredOnly ? undefined : 'text-status-filtered'} /> Explicit filtered
          </Button>
        </div>
        {evidence.isPending && <p role="status" className="p-4">Loading selected Attempt evidence; previous Attempt cells are cleared…</p>}
        {evidence.isError && <p role="alert" className="notice notice-error m-3">Task evidence unavailable. Run summary is not substituted for task truth.</p>}
        {evidence.data && <div className="grid min-w-0 xl:grid-cols-[minmax(0,1fr)_22rem]">
          <div className="flex min-w-0 flex-col">
            <div className="max-h-[34rem] overflow-auto"><table className="data-table min-w-max"><thead><tr><th className="sticky left-0 z-10">Sample / Process</th>{processes.map((process) => <th key={process}>{process}</th>)}</tr></thead><tbody>{[...groups.entries()].map(([key, group]) => <tr key={key}><th className="sticky left-0 z-10 bg-surface text-ink">{group.unassigned ? <span className="inline-flex items-center gap-1"><StatusGlyph status="PENDING" className="text-status-unassigned" /><span>UNASSIGNED</span></span> : <SampleIdentity sampleId={group.label} />}<span className="block font-normal text-ink-muted">{group.unassigned ? 'evidence absent or UNASSIGNED' : group.tasks[0]?.sample_attribution}</span></th>{processes.map((process) => { const task = group.tasks.find((item) => item.process === process); return <td key={process}>{task ? <button className={`flex min-w-28 items-center gap-1 rounded-md border px-2 py-1 text-left text-xs ${selected?.task_key === task.task_key ? 'border-accent bg-surface-selected' : 'border-border-hairline'}`} onClick={() => { setSelected(task); setLogOpen(false); }} aria-label={`${group.label} ${process} ${task.execution}${task.filtered_upstream ? ', explicit filtered upstream' : ''}`}><StatusGlyph status={task.execution} className={statusTone(task.execution)} /><span className={statusTone(task.execution)}>{task.execution}</span>{task.filtered_upstream && <span title="Explicit filtered upstream evidence"><StatusGlyph status="FILTERED" className="text-status-filtered" /></span>}</button> : <span className="inline-flex items-center gap-1 text-status-unassigned" title="No task evidence; not inferred filtered"><StatusGlyph status="UNKNOWN" /><span>UNKNOWN</span></span>}</td>; })}</tr>)}</tbody></table>{items.length === 0 && <p className="p-5 text-center text-sm text-ink-muted">No evidence matches these filters. Missing rows are never inferred as filtered.</p>}</div>
            <div className="flex flex-wrap items-center justify-between gap-2 border-t border-border-hairline px-3 py-2 text-xs text-ink-muted">
              <span>{items.length} shown · {allItems.length} loaded{evidence.hasNextPage ? ' · more cursor pages available' : ' · complete'}</span>
              {evidence.hasNextPage && (
                <Button size="sm" disabled={evidence.isFetchingNextPage} onClick={() => void evidence.fetchNextPage()}>
                  {evidence.isFetchingNextPage ? 'Loading more…' : 'Load more evidence'}
                </Button>
              )}
            </div>
          </div>
          <aside className="border-t border-border-hairline p-3 xl:border-l xl:border-t-0" aria-label="Task Inspector"><h3 className="mt-0 text-sm">Task Inspector · first click</h3>{selected ? <dl className="space-y-2 text-xs"><div><dt className="text-ink-muted">Execution</dt><dd><StatusPill status={selected.execution} />{selected.filtered_upstream && <StatusPill status="FILTERED" className="ml-2" />}</dd></div><div><dt className="text-ink-muted">Process / task key</dt><dd className="metric break-all">{selected.process}<br />{selected.task_key}</dd></div><div><dt className="text-ink-muted">Attribution</dt><dd>{selected.sample_attribution} · {selected.sample_id ?? 'null (not guessed)'}</dd></div><div><dt className="text-ink-muted">Exit status</dt><dd className="metric">{selected.exit_status ?? '—'}</dd></div><div><dt className="text-ink-muted">Attempt / hash</dt><dd className="metric break-all">{selected.attempt_id}<br />{selected.task_hash}</dd></div><div><dt className="text-ink-muted">Started / duration</dt><dd className="metric">{selected.started_at ?? '—'} · {selected.duration_seconds ?? '—'}s</dd></div><Button disabled={!selected.log_artifact_id} variant="primary" onClick={() => setLogOpen(true)}>{selected.log_artifact_id ? '.command.err · Open Full Log' : 'No log artifact'}</Button></dl> : <p className="text-sm text-ink-muted">Select a matrix cell to inspect execution, attribution, exit status and logs.</p>}</aside>
        </div>}
      </section>
      <Dialog open={resumeOpen} onOpenChange={setResumeOpen}><DialogContent><DialogTitle>Resume the same Run with -resume</DialogTitle><DialogDescription className="mt-2 text-sm text-ink-muted">No new Run is created. The server must recheck revision, parent Attempt drain, cache identity and cleanup scope.</DialogDescription><dl className="code-box mt-3"><dt>Parent Attempt</dt><dd>{attemptId}</dd><dt>Cache envelope</dt><dd>{run.cache_envelope_sha256 ?? 'null'}</dd><dt>Cleanup</dt><dd>{run.isolation_level} · {run.cleanup_scope}</dd></dl><div className="mt-4 flex justify-end gap-2"><Button onClick={() => setResumeOpen(false)}>Cancel</Button><Button variant="primary" disabled={action.isPending} onClick={() => action.mutate('resume')}>Confirm controlled resume</Button></div></DialogContent></Dialog>
      <Dialog open={cancelOpen} onOpenChange={setCancelOpen}><DialogContent><DialogTitle>Request Run cancellation</DialogTitle><DialogDescription className="mt-2 text-sm text-ink-muted"><AlertOctagon className="mr-1 inline" aria-hidden="true" size={15} />A stop signal is not a cancelled terminal state. The UI will keep reconciling until process-tree cleanup is confirmed.</DialogDescription><div className="mt-4 flex justify-end gap-2"><Button onClick={() => setCancelOpen(false)}>Keep running</Button><Button variant="danger" disabled={cancel.isPending} onClick={() => cancel.mutate()}>Confirm cancellation</Button></div></DialogContent></Dialog>
      {logOpen && selected?.log_artifact_id && <LogReader runId={run.run_id} taskKey={selected.task_key} artifactId={selected.log_artifact_id} onClose={() => setLogOpen(false)} />}
    </div>
  );
}
