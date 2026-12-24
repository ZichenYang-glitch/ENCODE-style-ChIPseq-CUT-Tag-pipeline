import { useEffect, useLayoutEffect, useMemo, useRef, useState } from 'react';
import { flushSync } from 'react-dom';
import { onlineManager, useInfiniteQuery, useQuery, useQueryClient } from '@tanstack/react-query';
import { ArrowDown, Copy, Download, ExternalLink, Folder, Layers } from 'lucide-react';
import { toast } from 'sonner';
import { fetchSessionState } from '../../api/authClient';
import { getRun, getRunGenerationHandoff, listRunArtifacts, listRunGenerations, listRunQcMetrics } from '../../api/generated/runs/runs';
import { getRunBrowserSession, readRunBrowserTrackBytes } from '../../api/generated/viewer/viewer';
import type {
  BrowserSessionResponse, GenerationSummary, HandoffResponse, RunGenerationsResponse, RunRecord, TrackInventoryItem,
} from '../../api/generated/models';
import { ApiError } from '../../api/fetcher';
import { downloadCanonicalBytes, verifyCanonicalBytes, type CanonicalVerification } from '../../domain/handoff/canonicalVerify';
import { currentHandoff, prunedArtifacts } from '../../domain/handoff/current';
import { ownership } from '../../domain/handoff/resultInventory';
import { reportSource, reportView } from '../../domain/handoff/qualityReport';
import { DigestCopy } from '../../components/scientific/DigestCopy';
import { GenerationPinBanner } from '../../components/scientific/GenerationPinBanner';
import { RunStatusPill, StatusPill } from '../../components/scientific/StatusPill';
import { Button } from '../../components/ui/button';
import { useAgentContext } from '../../app/agent-context';
import type { DownloadChoices } from './ArchiveActions';
import { GenerationActions } from './GenerationActions';
import { measurementSummary, QualityChecks, type QcFileTarget } from './QualityChecks';
import { fileAccessError, FileDownload, formatBytes, hasValidSize, useFileDownloads } from './ResultFile';
import { isReport, ResultFiles } from './ResultFiles';
import { SampleReport } from './SampleReport';

const identityError = 'A response pinned to the wrong generation was rejected.';
const summaryStyle = 'w-fit cursor-pointer rounded-md py-1 text-sm font-medium text-ink-muted hover:text-ink';

interface ResultAccess {
  userId?: string;
  checking: boolean;
  denied: boolean;
}

export function HandoffWorkbench({ run }: { run: RunRecord }) {
  // Share AuthProvider's request, but recheck even a fresh session on reconnect.
  const session = useQuery({
    queryKey: ['auth', 'session'], queryFn: fetchSessionState, retry: false,
    refetchOnMount: false, refetchOnReconnect: 'always',
  });
  // Observe the detail page's request, including its retry, without starting another one.
  const detail = useQuery({
    queryKey: ['run', run.run_id],
    queryFn: ({ signal }) => getRun(run.run_id, { signal }),
    enabled: false,
  });
  // A clock correction can make even zero-stale-time data look fresh.
  // Recheck the generation, handoff and files together on reconnect.
  const generations = useQuery({
    queryKey: ['generations', run.run_id],
    queryFn: ({ signal }) => listRunGenerations(run.run_id, { signal }),
    staleTime: 0,
    refetchOnReconnect: 'always',
  });
  if (generations.isPending) return <p role="status" className="text-sm text-ink-muted">Loading generations…</p>;
  if (generations.isError || generations.data.run_id !== run.run_id) {
    return <p role="alert" className="notice notice-error">Generation inventory unavailable for this run.</p>;
  }
  const access: ResultAccess = {
    // A failed refetch can still carry the previous account in data.
    userId: session.isSuccess && session.data.ok && session.data.authenticated === true && !session.data.setup_required
      ? session.data.principal?.user_id : undefined,
    checking: [session, detail, generations].some(query => query.fetchStatus !== 'idle'),
    // A denial invalidates the picks even if a paused retry later succeeds.
    denied: detail.isError || [detail.failureReason, generations.failureReason].some(fileAccessError),
  };
  return <GenerationPicker key={run.run_id} run={run} inventory={generations.data} access={access} />;
}

function GenerationPicker({ run, inventory, access }: {
  run: RunRecord; inventory: RunGenerationsResponse; access: ResultAccess;
}) {
  const [generationId, select] = useState(inventory.current_generation_id ?? '');
  const generation = inventory.generations.find((entry) => entry.generation_id === generationId);
  const current = inventory.current_generation_id;
  const singleCurrent = inventory.generations.length === 1 && generation?.current &&
    generationId === current && generation.state === 'retained';
  useEffect(() => {
    // The first results can arrive after an empty inventory was cached.
    if (!generationId && current) select(current);
  }, [generationId, current]);
  const { userId } = access;
  if (typeof userId !== 'string' || !userId.trim()) {
    if (access.checking) return <p role="status">Checking session…</p>;
    return <p role="alert" className="notice notice-error">Could not verify your session. Reload to try again.</p>;
  }
  return (
    <div className="min-w-0 space-y-5 [overflow-wrap:anywhere]" data-testid="handoff-workbench">
      {inventory.generations.length > 0 && !singleCurrent && (
        <div className="flex max-w-full flex-wrap items-center gap-2">
          <label className="text-xs font-medium text-ink-muted" htmlFor="generation-select">Result version</label>
          <select
            id="generation-select"
            className="input min-w-0 max-w-full text-xs sm:w-auto"
            title={generationId}
            value={generationId}
            onChange={(event) => select(event.target.value)}
          >
            {!generation && <option value={generationId} disabled>{generationId || 'Select version…'}</option>}
            {inventory.generations.map(({ generation_id: id, current, state }) => (
              <option key={id} value={id}>
                {current ? 'Current' : 'Historical'} · {id} · {state}
              </option>
            ))}
          </select>
        </div>
      )}
      {generation && typeof generation.manifest_sha256 !== 'string' ? (
        <p role="alert" className="notice notice-error">Manifest digest unavailable for this generation.</p>
      ) : generation ? (
        <PinnedResults
          key={`${userId}/${generationId}/${generation.attempt_id}/${generation.manifest_sha256}`}
          access={access}
          run={run}
          generation={generation}
          returnToCurrent={current && current !== generationId ? () => select(current) : undefined}
        />
      ) : generationId ? (
        <p role="alert" className="notice notice-warning">Generation {generationId} is no longer listed. No other generation was selected.</p>
      ) : (
        <p className="empty-state">
          {inventory.generations.length ? 'Select a result version.' : 'No results have been published for this run.'}
        </p>
      )}
    </div>
  );
}

interface PinProps {
  run: RunRecord;
  generation: GenerationSummary;
  access: ResultAccess;
  returnToCurrent?: () => void;
}

function PinnedResults({ run, generation, access, returnToCurrent }: PinProps) {
  const choices = useRef<DownloadChoices>({});
  const checks = useRef<HTMLDetailsElement>(null);
  const origin = useRef<HTMLButtonElement | null>(null);
  const destination = useRef<HTMLElement>(null);
  const pendingFocus = useRef<{ target: QcFileTarget; section: HTMLElement }>();
  const [target, setTarget] = useState<QcFileTarget>();
  const [failedDownloads, setFailedDownloads] = useState<Set<string>>(() => new Set());
  const [trackUnavailable, setTrackUnavailable] = useState(false);
  const { run_id: runId } = run;
  const { generation_id: generationId, attempt_id: attemptId, manifest_sha256: digest } = generation;
  const pin = useMemo(() => [runId, generationId, attemptId, digest], [runId, generationId, attemptId, digest]);
  const client = useQueryClient();
  const [waitingForReconnect, setWaitingForReconnect] = useState(false);
  useEffect(() => {
    let interrupted: string[][] = [];
    return onlineManager.subscribe(online => {
      if (!online) {
        // Keep actions suspended even if the previous reply arrives offline.
        interrupted = [
          ['auth', 'session'], ['run', runId], ['generations', runId],
          ['bundle-handoff', ...pin], ['result-files', ...pin],
        ].filter(key => client.getQueryState(key)?.fetchStatus === 'fetching');
        setWaitingForReconnect(interrupted.length > 0);
        return;
      }
      // QueryClient's reconnect shares in-flight requests. Replace interrupted
      // reads first, leaving paused retries to send their next request normally.
      for (const queryKey of interrupted) {
        if (client.getQueryState(queryKey)?.fetchStatus === 'paused') continue;
        void client.refetchQueries({ queryKey, exact: true, type: 'active' }, { cancelRefetch: true });
      }
      setWaitingForReconnect(false);
    });
  }, [client, runId, pin]);
  // Some endpoints only guarantee generation_id. Check the remaining pin
  // fields when the server includes them in the response.
  const matchesPin = (result: { generation_id: string }) =>
    result.generation_id === generationId &&
    (!('run_id' in result) || result.run_id === runId) &&
    (!('attempt_id' in result) || result.attempt_id === attemptId) &&
    (!('manifest_sha256' in result) || result.manifest_sha256 === digest);
  const bundle = useQuery({
    queryKey: ['bundle-handoff', ...pin],
    staleTime: 0,
    refetchOnReconnect: 'always',
    queryFn: async ({ signal }) => {
      const [handoff, qc, session] = await Promise.all([
        getRunGenerationHandoff(runId, generationId, undefined, { signal }),
        listRunQcMetrics(runId, { generation_id: generationId }, { signal }),
        getRunBrowserSession(runId, { generation_id: generationId }, { signal }),
      ]);
      if (
        handoff.run_id !== runId || handoff.generation_id !== generationId ||
        handoff.attempt_id !== attemptId || handoff.manifest_sha256 !== digest ||
        !matchesPin(qc) || session.run_id !== runId || !matchesPin(session) ||
        session.tracks.some((track) => track.generation_id !== generationId)
      ) throw new Error(identityError);
      return { handoff, qc, session, view: reportView(handoff, run.workflow_id) };
    },
    retry: false,
  });
  const files = useInfiniteQuery({
    queryKey: ['result-files', ...pin],
    staleTime: 0,
    refetchOnReconnect: 'always',
    initialPageParam: undefined as string | undefined,
    queryFn: async ({ pageParam, signal }) => {
      const result = await listRunArtifacts(runId, { generation_id: generationId, cursor: pageParam }, { signal });
      if (!matchesPin(result) || result.artifacts.some((file) => file.generation_id !== generationId)) {
        throw new Error(identityError);
      }
      return result;
    },
    getNextPageParam: (last) => last.next_cursor ?? undefined,
    retry: false,
  });

  const { setGrant } = useAgentContext();
  const artifacts = useMemo(() => files.data?.pages.flatMap((page) => page.artifacts) ?? [], [files.data]);
  const artifactIds = new Set(artifacts.map((file) => file.artifact_id));
  const next = files.data?.pages[files.data.pages.length - 1]?.next_cursor;
  const invalidFiles =
    artifacts.some(({ artifact_id: id }) => typeof id !== 'string' || !/^[A-Za-z0-9][A-Za-z0-9_.-]{0,127}$/.test(id)) ||
    artifactIds.size !== artifacts.length ||
    (next != null && (!next || files.data?.pageParams.includes(next)));
  // Pruning can change availability without changing the manifest digest.
  // Do not expose cached actions while refreshing either side of this pin.
  const loaded = bundle.isFetchedAfterMount && files.isFetchedAfterMount;
  const refreshing = !loaded || waitingForReconnect || access.checking ||
    bundle.fetchStatus !== 'idle' || files.isRefetching || files.isPaused;
  // A failed continuation leaves verified earlier pages intact. Identity and
  // access errors still invalidate the entire view.
  const retryPage = files.isFetchNextPageError && files.error?.message !== identityError &&
    (!(files.error instanceof ApiError) || files.error.status >= 500);
  const readable = !access.denied && bundle.isSuccess && (files.isSuccess || retryPage) &&
    !invalidFiles && generation.state === 'retained';
  const available = readable && !refreshing;
  // Keep choices through a pending refresh, never across denied access
  // or a missing or incomplete list.
  useLayoutEffect(() => {
    if (!readable || files.hasNextPage || !artifacts.length) choices.current = {};
  }, [readable, files.hasNextPage, artifacts.length]);
  useLayoutEffect(() => {
    const section = destination.current;
    const pending = pendingFocus.current;
    pendingFocus.current = target && section && files.hasNextPage ? { target, section } : undefined;
    if (!target || !section) return;
    // The last page may reveal a report. Don't pull focus back from the user.
    if (pending?.target === target && !pending.section.contains(document.activeElement)) return;
    section.focus({ preventScroll: true });
    section.scrollIntoView?.({ block: 'start' });
  }, [target, files.hasNextPage]);
  useEffect(() => {
    if (!available) return;
    setGrant({ kind: 'bundle', run_id: runId, generation_id: generationId, manifest_sha256: digest });
    return () => setGrant(null);
  }, [available, runId, generationId, digest, setGrant]);

  if ([bundle.error, files.error].some((error) => error instanceof ApiError && error.status === 410)) {
    return (
      <section role="alert" className="space-y-3 rounded-xl bg-surface-inset/60 p-5">
        <StatusPill status="FAILED" label="410 GONE — Generation Reclaimed" />
        <h3 className="text-base font-semibold text-ink">Tombstone for {generationId}</h3>
        <p className="text-sm text-ink-muted">This generation was reclaimed. No other generation was selected.</p>
        <div className="flex flex-wrap items-center gap-3 text-xs">
          <span>Attempt <code className="metric">{attemptId}</code></span>
          <span>Retention · {generation.retention_policy}</span>
          <DigestCopy value={digest} label="Former Manifest SHA-256" showLabel />
        </div>
        {returnToCurrent && <Button variant="primary" onClick={returnToCurrent}>Return explicitly to CURRENT</Button>}
      </section>
    );
  }
  if (bundle.isError || (files.isError && !retryPage) || invalidFiles) {
    return (
      <p role="alert" className="notice notice-error">
        {[bundle.error, files.error].some((error) => error?.message === identityError)
          ? identityError
          : 'Results unavailable for this generation. No other generation was selected.'}
      </p>
    );
  }
  // Keep the operation receipt mounted across its own inventory refresh.
  const actions = loaded && !access.denied && generation.state === 'retained' && (
    <div key="actions" hidden={refreshing}><GenerationActions run={run} generation={generation} /></div>
  );
  if (bundle.isPending || files.isPending || refreshing) {
    return <><p role="status" className="text-sm text-ink-muted">Loading result files…</p>{actions}</>;
  }
  if (!available || !files.data) return <p role="alert" className="notice notice-warning">Results unavailable · Generation {generationId} is {generation.state}.</p>;

  const { handoff, qc, session, view } = bundle.data;
  const pruned = prunedArtifacts(artifacts, handoff, qc, session, ...files.data.pages);
  const unavailable = new Set([...pruned, ...failedDownloads]);
  const inventory = files.hasNextPage ? undefined : artifactIds;
  const current = currentHandoff(handoff, qc, unavailable, inventory);
  // A complete copy is required even when a surviving profile is still ready.
  const canVerifyOffline = /^[0-9a-f]{64}$/.test(digest) && !trackUnavailable && unavailable.size === 0 &&
    artifacts.every(hasValidSize) && !hasMissingMembers(handoff, session, inventory);
  const summary = measurementSummary(qc.metrics);
  const { runOnly, unknownSampleMetrics } = summary;
  const ready = current.status === 'Ready';
  const hasChecks = qc.metrics.length > 0 || qc.matrix_columns.length > 0 || current.matrices?.length !== 0;
  const downloadable = new Set(artifacts.filter(file => hasValidSize(file) && !unavailable.has(file.artifact_id))
    .map(file => file.artifact_id));
  // An explicitly empty profile list differs from an omitted one. Only describe
  // download scope after the complete file inventory confirms it.
  const wholeRunDownload = runOnly && qc.ready_handoff === false && !qc.matrix_columns.length &&
    current.matrices?.length === 0 && !handoff.issues.length &&
    'handoffs' in handoff && Array.isArray(handoff.handoffs) && handoff.handoffs.length === 0 &&
    !files.hasNextPage && downloadable.size > 0 && artifacts.every(file => ownership(file).kind === 'run');
  const source = view && reportSource(view, artifacts);
  const preview = view && (source || files.hasNextPage) ? view : undefined;
  const reports = artifacts.filter(file => file.artifact_id !== source?.artifact_id && downloadable.has(file.artifact_id) && isReport(file));
  const sourceId = target?.kind === 'source' && !files.hasNextPage && downloadable.has(target.id) ? target.id : undefined;
  const showReport = sourceId && sourceId === source?.artifact_id;
  const tracks = availableTracks(session, unavailable);
  const sourceTrack = sourceId && tracks.find(track => track.artifact_id === sourceId && track.status === 'ready');
  const reportUnavailable = (id: string) => {
    // Revoke the other transfer before a second response can resolve in the
    // same turn. A batched render could otherwise let those bytes reach disk.
    flushSync(() => setFailedDownloads((ids) => new Set(ids).add(id)));
  };
  const reviewChecks = () => {
    const details = checks.current;
    if (!details) return;
    details.open = true;
    details.querySelector('summary')?.focus({ preventScroll: true });
    // Reveal the affected measurement inside the scrolling list without reordering it.
    const unknown = details.querySelector('[data-membership="unknown"][data-sample]') ??
      details.querySelector('[data-membership="unknown"]');
    unknown?.scrollIntoView?.({ block: 'center' });
    details.scrollIntoView?.({ block: 'start' });
  };
  const review = hasChecks && (!ready || unknownSampleMetrics > 0) && (
    <Button variant="ghost" size="sm" className="text-status-filtered hover:bg-surface" aria-controls="quality-checks" onClick={reviewChecks}>
      Review quality checks <ArrowDown aria-hidden="true" size={14} />
    </Button>
  );
  const missingOutputs = current.blocked.some(({ reasons }) =>
    reasons.some(code => code.startsWith('MISSING_ROLE.') || code.startsWith('MISSING_OWNER.')));
  const warning = !wholeRunDownload && (current.status === 'Blocked' || current.blocked.length > 0);
  return (
    <>
      <section aria-label="Result status" className="flex flex-wrap items-center gap-x-4 gap-y-2 text-xs text-ink-muted">
        <RunStatusPill run={run} />
        <section role="status" aria-label="Current handoff"
          className={warning ? 'notice notice-warning order-last w-full' : undefined}>
          <strong className="sr-only">Current handoff · {current.status}</strong>
          {wholeRunDownload ? (
            <details>
              <summary className="w-fit py-1">Whole-run download only</summary>
              <p>No downstream handoff is listed for this version.</p>
              {review}
            </details>
          ) : (
            <div className="flex flex-wrap items-center justify-between gap-2">
              <div className="space-y-1">
                {current.status === 'Blocked' && <strong>Downstream handoff blocked</strong>}
                {current.status === 'Unconfirmed' && <p>Downstream handoff unconfirmed</p>}
                {current.unknown && (
                  <p>{current.matrices?.some(matrix => matrix.unknown.length)
                    ? 'Some samples have unknown matrix membership.'
                    : unknownSampleMetrics
                      ? `Sample membership is unknown for ${unknownSampleMetrics} ${unknownSampleMetrics === 1 ? 'measurement' : 'measurements'}.`
                      : 'QC membership is unknown.'}</p>
                )}
                {ready && current.blocked.length > 0 && <strong>Some downstream handoffs are blocked</strong>}
                {missingOutputs && <p>Required outputs are missing.</p>}
                {(ready || current.blocked.length > 0) && (
                  <details>
                    <summary className="w-fit py-0.5">
                      {current.blocked.length ? 'Handoff details' : <StatusPill status="READY" label="Ready for handoff" />}
                    </summary>
                    {current.ready.map(profile => <p key={profile}>{profile} · Ready</p>)}
                    {current.blocked.map(({ profile, reasons }) => (
                      <p key={profile}>{[profile, 'Blocked', ...reasons].join(' · ')}</p>
                    ))}
                  </details>
                )}
              </div>
              {review}
            </div>
          )}
        </section>
        <div className="ml-auto flex flex-wrap gap-2">
          {tracks.length > 0 && (
            <a href="#result-tracks" className="button-secondary"><Layers size={15} aria-hidden /> Tracks · {tracks.length}</a>
          )}
          {(hasChecks || preview) && (artifacts.length > 0 || files.hasNextPage) && (
            <a href="#result-files" className="button-secondary">
              <Folder size={15} aria-hidden />
              {reports.length && !target ? 'Reports and files'
                : !target && !files.hasNextPage && downloadable.size
                  ? `${downloadable.size} downloadable ${downloadable.size === 1 ? 'file' : 'files'}` : 'Files'}
            </a>
          )}
        </div>
      </section>
      {handoff.issues.map((issue, index) => (
        <p className={`notice ${issue.severity === 'error' ? 'notice-error' : 'notice-warning'}`} key={index}>
          <strong>{issue.code}</strong> · {issue.message} {issue.hint}
        </p>
      ))}
      {preview && (
        <SampleReport view={preview} source={source} destination={showReport ? destination : undefined}
          handoff={handoff} metrics={qc.metrics} artifacts={artifacts}
          more={files.hasNextPage} unavailable={unavailable} onUnavailable={reportUnavailable} />
      )}
      {hasChecks && (
        <QualityChecks qc={qc} matrices={current.matrices} summary={summary} detailsRef={checks} compare={!preview}
          canLocateSource={id => downloadable.has(id) || (files.hasNextPage && !artifactIds.has(id) && !unavailable.has(id))}
          onLocate={(next, button) => { origin.current = button; setTarget(next); }}
        />
      )}
      <ResultFiles
        choices={choices}
        downloadable={downloadable}
        target={target}
        sourcePreview={sourceTrack && <TrackLink session={session} track={sourceTrack} />}
        destination={showReport ? undefined : destination}
        onClearTarget={() => setTarget(undefined)}
        onBackToQC={() => {
          if (!origin.current?.isConnected || !checks.current) return reviewChecks();
          checks.current.open = true;
          origin.current.focus({ preventScroll: true });
          origin.current.scrollIntoView?.({ block: 'center' });
        }}
        runId={runId}
        generationId={generationId}
        artifacts={artifacts}
        pruned={pruned}
        tracks={session.tracks}
        unavailable={unavailable}
        more={files.hasNextPage}
        loadForReport={!!view}
        reports={reports}
        loadingMore={files.isFetching}
        pageFailed={retryPage}
        onLoadMore={() => void files.fetchNextPage({ cancelRefetch: false })}
        onUnavailable={reportUnavailable}
      />
      <BundleManifest handoff={handoff} generation={generation} canVerifyOffline={canVerifyOffline} />
      <Tracks session={session} tracks={tracks} onUnavailable={() => setTrackUnavailable(true)} />
      {actions}
    </>
  );
}

function hasMissingMembers(handoff: HandoffResponse, session: BrowserSessionResponse, inventory?: ReadonlySet<string>) {
  if (handoff.issues.some((issue) => issue.code === 'ARTIFACT_PRUNED')) return true;
  if ('unavailable' in session && Array.isArray(session.unavailable) && session.unavailable.length) return true;
  if (!('handoffs' in handoff) || !Array.isArray(handoff.handoffs)) return false;
  return handoff.handoffs.some((profile) =>
    (Array.isArray(profile?.reason_codes) && profile.reason_codes.includes('ARTIFACT_PRUNED')) ||
    (inventory && Array.isArray(profile?.member_artifact_ids) &&
      profile.member_artifact_ids.some((id: string) => !inventory.has(id))));
}

function OfflineVerification({ digest }: { digest: string }) {
  const command = `helixweave bundle verify . --manifest-sha256 ${digest} --json`;
  const field = useRef<HTMLTextAreaElement>(null);
  const [feedback, setFeedback] = useState('');
  const copy = async () => {
    try {
      await navigator.clipboard.writeText(command);
      setFeedback('Verification command copied.');
    } catch {
      field.current?.focus();
      field.current?.select();
      setFeedback('Clipboard unavailable. Copy the command manually.');
    }
  };
  return (
    <details className="space-y-2">
      <summary className={summaryStyle}>Verify this version offline</summary>
      <p className="text-xs leading-5 text-ink-muted">
        Run this read-only check from the root of the complete generation. The dot (.) means the current directory.
        Neither bundle.json alone nor a ZIP of selected files is sufficient.
      </p>
      <textarea
        ref={field} aria-label="Offline verification command" readOnly spellCheck={false}
        className="code-box block w-full resize-y [field-sizing:content] max-sm:min-h-32" rows={3} value={command}
      />
      <div className="flex flex-wrap items-center gap-2">
        <Button type="button" size="sm" className="max-sm:min-h-10" onClick={() => void copy()}>
          <Copy aria-hidden="true" size={13} /> Copy verification command
        </Button>
        <span role="status" className="text-xs text-ink-muted">{feedback}</span>
      </div>
    </details>
  );
}

function BundleManifest({ handoff, generation, canVerifyOffline }: {
  handoff: HandoffResponse; generation: GenerationSummary; canVerifyOffline: boolean;
}) {
  const [verification, setVerification] = useState<CanonicalVerification | null>(null);
  const [sent, setSent] = useState(false);
  const { bundle_json: canonical, bundle_json_sha256: expected } = handoff;
  useEffect(() => {
    let active = true;
    setVerification(null);
    void verifyCanonicalBytes(canonical, expected)
      .catch(() => ({ status: 'unavailable', digest: null } as const))
      .then((result) => { if (active) setVerification(result); });
    return () => { active = false; };
  }, [canonical, expected]);

  const copyCanonical = async () => {
    try {
      await navigator.clipboard.writeText(canonical);
      toast.success('Copied bundle.json');
    } catch {
      toast.error('Clipboard unavailable. Download bundle.json instead.');
    }
  };
  const download = () => {
    try {
      downloadCanonicalBytes(canonical, generation.generation_id);
      setSent(true);
    } catch {
      setSent(false);
      toast.error('Could not send bundle.json to the browser.');
    }
  };

  return (
    <section className="space-y-3 border-t border-border-hairline pt-5" aria-label="Bundle manifest">
      <div className="flex flex-wrap items-center justify-between gap-3">
        <div className="space-y-1">
          <div className="flex flex-wrap items-center gap-2">
            <h3 className="font-semibold text-ink">Bundle manifest</h3>
            {!verification && <span className="text-xs text-ink-muted">Verifying bundle.json…</span>}
            {verification?.status === 'verified' && <StatusPill status="SUCCEEDED" label="bundle.json SHA-256 Verified" />}
            {verification?.status === 'mismatch' && <StatusPill status="FAILED" label="bundle.json SHA-256 Mismatch" />}
            {verification?.status === 'unavailable' && <StatusPill status="UNKNOWN" label="bundle.json not verified in this browser" />}
          </div>
          <p className="text-xs text-ink-muted">This check covers only the original bundle.json.</p>
        </div>
        <div className="space-y-1">
          <Button size="sm" onClick={download}>
            <Download aria-hidden="true" size={14} /> Download bundle.json
          </Button>
          {sent && <p role="status" className="text-xs text-ink-muted">Manifest sent to browser</p>}
        </div>
      </div>
      {canVerifyOffline && <OfflineVerification digest={generation.manifest_sha256} />}
      <details className="space-y-3">
        <summary className={summaryStyle}>Result version and original JSON</summary>
        <GenerationPinBanner generation={generation} />
        <div className="flex flex-wrap items-center justify-between gap-2">
          <DigestCopy value={expected} label="bundle.json SHA-256" showLabel />
          <Button size="sm" onClick={() => void copyCanonical()}>
            <Copy aria-hidden="true" size={13} /> Copy canonical JSON
          </Button>
        </div>
        <pre className="code-box max-h-96" tabIndex={0}>{canonical}</pre>
        {handoff.consumers.map((consumer) => (
          <div className="space-y-2" key={consumer.consumer_id}>
            <h4 className="text-sm font-medium">{consumer.display_name} <code className="metric">{consumer.consumer_id}</code></h4>
            <ol className="code-box list-inside list-decimal" aria-label="Arguments">
              {consumer.argv.map((arg, index) => <li key={index}>{arg}</li>)}
            </ol>
          </div>
        ))}
      </details>
    </section>
  );
}

function availableTracks(session: BrowserSessionResponse, unavailable: ReadonlySet<string>) {
  // An unavailable pair can still have a downloadable data file.
  const missingTracks = new Set('unavailable' in session && Array.isArray(session.unavailable)
    ? session.unavailable.map((item) => item?.artifact_id) : []);
  return session.tracks.filter((track) => !unavailable.has(track.artifact_id) && !missingTracks.has(track.artifact_id));
}

function TrackLink({ session, track }: { session: BrowserSessionResponse; track: TrackInventoryItem }) {
  return (
    <a
      className="button-secondary text-xs"
      href={`/viewer.html?run_id=${encodeURIComponent(session.run_id)}&generation_id=${encodeURIComponent(session.generation_id)}&artifact_id=${encodeURIComponent(track.artifact_id)}`}
      target="_blank"
      rel="noopener noreferrer"
    >
      <ExternalLink aria-hidden="true" size={12} /> Open pinned track
    </a>
  );
}

function Tracks({ session, tracks, onUnavailable }: {
  session: BrowserSessionResponse; tracks: TrackInventoryItem[]; onUnavailable: () => void;
}) {
  if (!tracks.length) return null;
  return (
    <section id="result-tracks" tabIndex={-1} className="scroll-mt-20 space-y-3">
      <h3 className="font-semibold text-ink">Browser tracks</h3>
      <div className="overflow-auto rounded-lg border border-border-hairline" tabIndex={0}>
        <table className="data-table min-w-[40rem]" aria-label="Browser tracks">
          <thead>
            <tr><th>Track</th><th>Status</th><th>Reason</th><th>Data / index bytes</th><th>Range</th><th>Viewer</th></tr>
          </thead>
          <tbody>
            {tracks.map((track) => (
              <tr key={track.artifact_id}>
                <td>{track.name}<span className="metric block text-ink-muted">{track.format} · {track.artifact_id}</span></td>
                <td>
                  <StatusPill status={track.status === 'ready' ? 'READY' : track.status === 'deferred' ? 'DEFERRED'
                    : track.status === 'source_too_large' ? 'SOURCE_TOO_LARGE' : 'UNINDEXABLE'} />
                </td>
                <td><code className="metric">{track.reason_code ?? '—'}</code></td>
                <td className="metric">{formatBytes(track.data_size)} / {formatBytes(track.index_size)}</td>
                <td>
                  {track.status === 'ready' && <TrackRange session={session} track={track} onUnavailable={onUnavailable} />}
                </td>
                <td>
                  {track.status === 'ready' ? <TrackLink session={session} track={track} />
                    : <span className="text-xs text-ink-muted">Unavailable</span>}
                </td>
              </tr>
            ))}
          </tbody>
        </table>
      </div>
    </section>
  );
}

function TrackRange({ session, track, onUnavailable }: {
  session: BrowserSessionResponse; track: TrackInventoryItem; onUnavailable: () => void;
}) {
  const downloads = useFileDownloads();
  if (!Number.isSafeInteger(track.data_size) || track.data_size <= 0) {
    return <span className="text-xs text-ink-muted">{track.data_size === 0 ? 'Empty file' : 'Size unavailable'}</span>;
  }
  const count = Math.min(track.data_size, 1024);
  return (
    <FileDownload
      downloads={downloads} fileKey={track.artifact_id}
      filename={`${track.artifact_id}.range.bin`}
      label={`Range 0–${count - 1}`}
      onUnavailable={onUnavailable}
      expectedBytes={count}
      load={(signal) => readRunBrowserTrackBytes(session.run_id, track.artifact_id, session.generation_id, 'data', {
        headers: { Range: `bytes=0-${count - 1}` }, signal,
      })}
    />
  );
}
