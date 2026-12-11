import { useEffect, useMemo, useState } from 'react';
import { useQuery, useQueryClient } from '@tanstack/react-query';
import { AlertOctagon, ChevronDown, ChevronRight, Copy, Download, ExternalLink, Scissors, ShieldAlert, Trash2 } from 'lucide-react';
import { toast } from 'sonner';
import { downloadRunArtifact, getRunGenerationHandoff, listRunArtifacts, listRunGenerations, listRunQcMetrics } from '../../api/generated/runs/runs';
import { getRunBrowserSession, readRunBrowserTrackBytes } from '../../api/generated/viewer/viewer';
import type { RunRecord } from '../../api/generated/models';
import { ApiError } from '../../api/fetcher';
import { csrfHeader } from '../../api/authClient';
import { saveArtifactBlob } from '../../domain/handoff/artifactDownload';
import { downloadCanonicalBytes, verifyCanonicalBytes, type CanonicalVerification } from '../../domain/handoff/canonicalVerify';
import { DigestCopy } from '../../components/scientific/DigestCopy';
import { GenerationPinBanner } from '../../components/scientific/GenerationPinBanner';
import { StatusPill } from '../../components/scientific/StatusPill';
import { Button } from '../../components/ui/button';
import { Dialog, DialogContent, DialogDescription, DialogTitle } from '../../components/ui/dialog';
import { Panel, PanelHeader } from '../../components/ui/panel';
import { useAgentContext } from '../../app/agent-context';

function formatBytes(bytes: number | null | undefined): string {
  if (bytes === null || bytes === undefined) return '—';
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

export function HandoffWorkbench({ run }: { run: RunRecord }) {
  const generations = useQuery({ queryKey: ['generations', run.run_id], queryFn: () => listRunGenerations(run.run_id) });
  const [generationId, setGenerationId] = useState('');
  const [vaultExpanded, setVaultExpanded] = useState(false);

  useEffect(() => {
    if (!generationId && generations.data?.current_generation_id) setGenerationId(generations.data.current_generation_id);
  }, [generations.data, generationId]);

  const generation = generations.data?.generations.find((item) => item.generation_id === generationId);
  const bundle = useQuery({
    queryKey: ['bundle-handoff', run.run_id, generationId],
    queryFn: async ({ signal }) => {
      const [handoff, artifacts, qc, session] = await Promise.all([
        getRunGenerationHandoff(run.run_id, generationId, { signal }),
        listRunArtifacts(run.run_id, { generation_id: generationId }, { signal }),
        listRunQcMetrics(run.run_id, { generation_id: generationId }, { signal }),
        getRunBrowserSession(run.run_id, { generation_id: generationId }, { signal }),
      ]);
      if (
        handoff.generation_id !== generationId ||
        artifacts.generation_id !== generationId ||
        qc.generation_id !== generationId ||
        session.generation_id !== generationId ||
        session.tracks.some((track) => track.generation_id !== generationId) ||
        artifacts.artifacts.some((artifact) => artifact.generation_id !== generationId)
      ) {
        throw new Error('GENERATION_IDENTITY_MISMATCH');
      }
      return { handoff, artifacts, qc, session };
    },
    enabled: Boolean(generationId),
    retry: false,
  });

  const [verification, setVerification] = useState<CanonicalVerification | null>(null);
  useEffect(() => {
    setVerification(null);
    if (!bundle.data?.handoff) return;
    let active = true;
    void verifyCanonicalBytes(bundle.data.handoff.bundle_json, bundle.data.handoff.bundle_json_sha256)
      .then((result) => { if (active) setVerification(result); });
    return () => { active = false; };
  }, [bundle.data?.handoff]);

  const { setGrant } = useAgentContext();
  useEffect(() => {
    if (generation && bundle.data) {
      setGrant({ kind: 'bundle', run_id: run.run_id, generation_id: generation.generation_id, manifest_sha256: generation.manifest_sha256 });
    }
  }, [run.run_id, generation, bundle.data, setGrant]);
  useEffect(() => () => setGrant(null), [setGrant]);

  const [lifecycle, setLifecycle] = useState<'prune' | 'delete' | null>(null);
  const [confirmation, setConfirmation] = useState('');
  const [roles, setRoles] = useState('intermediate_cache');
  const [lifecycleMessage, setLifecycleMessage] = useState<string | null>(null);
  const [lifecyclePending, setLifecyclePending] = useState(false);

  const qcGroups = useMemo(() => {
    const groups = { published: 0, excluded_trim: 0, excluded_mapping: 0, unknown: 0 };
    for (const metric of bundle.data?.qc.metrics ?? []) groups[metric.membership] += 1;
    return groups;
  }, [bundle.data]);

  const queryClient = useQueryClient();
  const gone = bundle.error instanceof ApiError && bundle.error.status === 410;
  const parsedRoles = useMemo(() => roles.split(',').map((role) => role.trim()).filter(Boolean), [roles]);

  const submitLifecycle = async () => {
    if (!generation || confirmation !== generation.generation_id) return;
    const isDelete = lifecycle === 'delete';
    if (!isDelete && parsedRoles.length === 0) return;
    setLifecyclePending(true);
    setLifecycleMessage(null);
    try {
      const response = await fetch(`/api/v1/runs/${encodeURIComponent(run.run_id)}/generations`, {
        method: 'DELETE',
        credentials: 'same-origin',
        headers: { 'Content-Type': 'application/json', ...csrfHeader() },
        body: JSON.stringify(
          isDelete
            ? {
              mode: 'generation',
              generation_id: generation.generation_id,
              manifest_sha256: generation.manifest_sha256,
              expected_revision: run.revision,
              operation_key: crypto.randomUUID(),
            }
            : {
              mode: 'artifacts',
              generation_id: generation.generation_id,
              manifest_sha256: generation.manifest_sha256,
              artifact_roles: parsedRoles,
              expected_revision: run.revision,
              operation_key: crypto.randomUUID(),
            },
        ),
      });
      if (!response.ok) throw new Error(`${response.status} lifecycle rejection`);
      setLifecycleMessage(
        isDelete
          ? 'Explicit deletion accepted; audit/tombstone is authoritative.'
          : 'Role pruning accepted; immutable pruned tombstone recorded without rewriting the old manifest.',
      );
      setLifecycle(null);
      setConfirmation('');
      await Promise.all([
        queryClient.invalidateQueries({ queryKey: ['generations', run.run_id] }),
        queryClient.invalidateQueries({ queryKey: ['run', run.run_id] }),
        queryClient.invalidateQueries({ queryKey: ['bundle-handoff', run.run_id, generation.generation_id] }),
      ]);
    } catch (error) {
      setLifecycleMessage(error instanceof Error ? error.message : 'Lifecycle request failed.');
    } finally {
      setLifecyclePending(false);
    }
  };

  if (generations.isPending) {
    return (
      <div role="status" className="panel space-y-2.5 p-4">
        <div className="skeleton-bar w-64" />
        <div className="skeleton-bar h-24 w-full" />
        <p className="m-0 text-xs text-ink-muted">Loading immutable generations…</p>
      </div>
    );
  }
  if (generations.isError) return <p role="alert" className="notice notice-error">Generation inventory unavailable.</p>;

  const copyCanonical = async () => {
    if (!bundle.data?.handoff.bundle_json) return;
    await navigator.clipboard.writeText(bundle.data.handoff.bundle_json);
    toast.success('Canonical bundle.json bytes copied');
  };

  return (
    <div className="space-y-3" data-testid="handoff-workbench">
      <section className="panel flex flex-wrap items-end justify-between gap-3 px-3.5 py-2.5">
        <div className="min-w-0">
          <label className="label" htmlFor="generation-select">Generation pin · never auto-fallback</label>
          <select
            id="generation-select"
            className="input min-w-72 font-mono text-xs"
            value={generationId}
            onChange={(event) => { setGenerationId(event.target.value); setLifecycleMessage(null); }}
          >
            <option value="">Select generation…</option>
            {generations.data.generations.map((item) => (
              <option key={item.generation_id} value={item.generation_id}>
                {item.generation_id} · {item.state}{item.current ? ' · CURRENT' : ''}
              </option>
            ))}
          </select>
        </div>
        {generation && !gone && generation.state !== 'deleted' && (
          <div className="flex flex-wrap items-center gap-2">
            <Button size="sm" onClick={() => { setConfirmation(''); setLifecycle('prune'); }}>
              <Scissors aria-hidden="true" size={13} /> Prune by role…
            </Button>
            <Button size="sm" variant="danger" onClick={() => { setConfirmation(''); setLifecycle('delete'); }}>
              <Trash2 aria-hidden="true" size={13} /> Explicit delete…
            </Button>
          </div>
        )}
      </section>

      {generations.data.generations.length === 0 && (
        <div className="empty-state">
          <p className="m-0 font-medium text-ink">No immutable generations published yet.</p>
          <p className="m-0 text-xs">Complete an Attempt to seal the first immutable generation under generations/&lt;g&gt;/.</p>
        </div>
      )}

      {gone && generation && (
        <section role="alert" className="panel overflow-hidden border-status-failed">
          <div className="flex items-center justify-between gap-2 border-b border-status-failed/40 bg-[var(--hw-tint-failed)] px-4 py-2.5">
            <StatusPill status="FAILED" label="410 GONE — Generation Reclaimed" />
            <span className="metric-chip">{generation.retention_policy}</span>
          </div>
          <div className="space-y-3 p-5 text-center">
            <h2 className="m-0 text-base font-semibold text-ink">Tombstone for {generation.generation_id}</h2>
            <p className="mx-auto m-0 max-w-xl text-sm text-ink-muted">
              This historical generation was pruned or reclaimed. Its immutable identity and tombstone remain preserved; the workbench did not silently jump to CURRENT.
            </p>
            <div className="mx-auto flex max-w-2xl flex-wrap items-center justify-center gap-3 rounded-md border border-border-hairline bg-surface-inset/50 px-3 py-2 text-xs">
              <span>Attempt <code className="metric-chip">{generation.attempt_id}</code></span>
              <DigestCopy value={generation.manifest_sha256} label="Former Manifest SHA-256" showLabel />
            </div>
            {generations.data.current_generation_id && generations.data.current_generation_id !== generation.generation_id && (
              <div className="pt-1">
                <Button variant="primary" onClick={() => setGenerationId(generations.data.current_generation_id ?? '')}>
                  Return explicitly to CURRENT
                </Button>
              </div>
            )}
          </div>
        </section>
      )}

      {!gone && bundle.isError && (
        <p role="alert" className="notice notice-error">
          {bundle.error instanceof Error && bundle.error.message === 'GENERATION_IDENTITY_MISMATCH'
            ? 'A response pinned to the wrong generation was rejected.'
            : 'Bundle data unavailable; no alternate generation was substituted.'}
        </p>
      )}

      {!gone && !bundle.isError && generation && generation.state !== 'deleted' && bundle.data && (
        <>
          <GenerationPinBanner generation={generation} />

          <Panel>
            <PanelHeader
              title="Canonical Vault · original server bytes"
              actions={
                <div className="flex flex-wrap items-center gap-2">
                  {verification?.status === 'verified' && (
                    <span className="inline-flex items-center rounded border px-2 py-0.5 tone-published">
                      <StatusPill status="SUCCEEDED" label="SHA-256 Verified" />
                    </span>
                  )}
                  {verification?.status === 'mismatch' && (
                    <span className="inline-flex items-center rounded border px-2 py-0.5 tone-failed">
                      <StatusPill status="FAILED" label="SHA-256 Mismatch" />
                    </span>
                  )}
                  {verification?.status === 'unavailable' && (
                    <StatusPill status="UNKNOWN" label="Not verified in this browser" />
                  )}
                  <Button size="sm" onClick={() => void copyCanonical()}>
                    <Copy aria-hidden="true" size={13} /> Copy canonical JSON
                  </Button>
                  <Button size="sm" onClick={() => downloadCanonicalBytes(bundle.data.handoff.bundle_json, generation.generation_id)}>
                    <Download aria-hidden="true" size={13} /> Download original
                  </Button>
                  <Button size="sm" variant="ghost" onClick={() => setVaultExpanded((v) => !v)} aria-expanded={vaultExpanded}>
                    {vaultExpanded ? <ChevronDown aria-hidden="true" size={14} /> : <ChevronRight aria-hidden="true" size={14} />}
                    <span>{vaultExpanded ? 'Compact' : 'Expand'}</span>
                  </Button>
                </div>
              }
            >
              <p className="m-0 font-mono text-xs text-ink-muted">bundle_json_sha256={bundle.data.handoff.bundle_json_sha256}</p>
            </PanelHeader>
            <pre className={`code-box m-3 ${vaultExpanded ? 'max-h-96' : 'max-h-36'}`}>
              {bundle.data.handoff.bundle_json}
            </pre>
          </Panel>

          <Panel>
            <PanelHeader title="QC reconciliation · matrix headers are membership truth" />
            <div className="grid grid-cols-2 gap-2.5 p-3 md:grid-cols-4">
              {(
                [
                  ['published', qcGroups.published, 'tone-published text-status-published'],
                  ['excluded_trim', qcGroups.excluded_trim, 'border-border-hairline bg-surface-inset/45 text-ink'],
                  ['excluded_mapping', qcGroups.excluded_mapping, qcGroups.excluded_mapping > 0 ? 'tone-filtered text-status-filtered' : 'border-border-hairline bg-surface-inset/45 text-ink'],
                  ['unknown', qcGroups.unknown, qcGroups.unknown > 0 ? 'tone-failed text-status-failed' : 'border-border-hairline bg-surface-inset/45 text-ink'],
                ] as const
              ).map(([key, count, tone]) => (
                <div className={`rounded-md border p-3 ${tone}`} key={key}>
                  <span className="font-mono text-[11px] uppercase tracking-wider text-ink-muted">{key}</span>
                  <strong className="metric mt-1 block text-2xl font-semibold">{count}</strong>
                </div>
              ))}
            </div>
            <div className="space-y-2 px-3 pb-3">
              <p className="notice m-0">
                Warnings are not matrix exclusions. Missing measurements show <code className="metric-chip">missing/not_applicable + reason_code</code>, never zero.
              </p>
              {qcGroups.unknown > 0 && (
                <p className="notice notice-warning m-0 font-medium">
                  unknown &gt; 0 · Ready handoff is blocked regardless of presentation.
                </p>
              )}
              <p className="m-0 text-xs text-ink-muted">
                Actual matrix columns: <code className="metric-chip">{bundle.data.qc.matrix_columns.join(', ') || 'none'}</code>
              </p>
            </div>
          </Panel>

          <Panel>
            <PanelHeader
              title="Artifact Inventory · same immutable generation"
              actions={<span className="metric-chip">{bundle.data.artifacts.artifacts.length} artifact(s)</span>}
            />
            <div className="overflow-auto">
              <table className="data-table min-w-[64rem]">
                <thead>
                  <tr>
                    <th>Role</th>
                    <th>Entity</th>
                    <th>Unit</th>
                    <th>Scaling</th>
                    <th>Protocol</th>
                    <th>File</th>
                    <th className="text-right">Bytes</th>
                    <th>Action</th>
                  </tr>
                </thead>
                <tbody>
                  {bundle.data.artifacts.artifacts.map((artifact) => (
                    <tr key={artifact.artifact_id}>
                      <td className="font-mono font-medium text-ink">{artifact.role}</td>
                      <td>{artifact.entity_level}</td>
                      <td className="metric">{artifact.unit}</td>
                      <td className="metric">{artifact.scaling}</td>
                      <td className="metric">{artifact.protocol}</td>
                      <td>
                        <span className="font-mono text-xs text-ink">{artifact.filename}</span>
                        <span className="block font-mono text-[10px] text-ink-muted">{artifact.artifact_id}</span>
                      </td>
                      <td className="metric text-right" title={`${artifact.size_bytes} bytes`}>
                        {formatBytes(artifact.size_bytes)}
                        <span className="block text-[10px] text-ink-muted">{artifact.size_bytes} B</span>
                      </td>
                      <td>
                        <Button
                          size="sm"
                          onClick={async () => saveArtifactBlob(await downloadRunArtifact(run.run_id, artifact.artifact_id, { generation_id: generation.generation_id }), artifact.filename)}
                        >
                          <Download aria-hidden="true" size={12} /> Download
                        </Button>
                      </td>
                    </tr>
                  ))}
                </tbody>
              </table>
              {bundle.data.artifacts.artifacts.length === 0 && (
                <div className="empty-state m-3">
                  <p className="m-0 text-xs">No published artifacts listed in this generation.</p>
                </div>
              )}
            </div>
          </Panel>

          <Panel>
            <PanelHeader
              title="Track Inventory · Range + controlled ExternalViewerLink"
              actions={<span className="metric-chip">{bundle.data.session.tracks.length} track(s)</span>}
            />
            <div className="overflow-auto">
              <table className="data-table min-w-[56rem]">
                <thead>
                  <tr>
                    <th>Track</th>
                    <th>Status</th>
                    <th>Reason</th>
                    <th className="text-right">Data / index bytes</th>
                    <th>Range</th>
                    <th>Viewer</th>
                  </tr>
                </thead>
                <tbody>
                  {bundle.data.session.tracks.map((track) => (
                    <tr key={track.artifact_id}>
                      <td>
                        <span className="font-medium text-ink">{track.name}</span>
                        <span className="block font-mono text-[10px] text-ink-muted">{track.format} · {track.artifact_id}</span>
                      </td>
                      <td>
                        <StatusPill
                          status={
                            track.status === 'ready'
                              ? 'READY'
                              : track.status === 'deferred'
                                ? 'DEFERRED'
                                : track.status === 'source_too_large'
                                  ? 'SOURCE_TOO_LARGE'
                                  : 'UNINDEXABLE'
                          }
                        />
                      </td>
                      <td><code className="metric-chip">{track.reason_code ?? '—'}</code></td>
                      <td className="metric text-right">
                        {formatBytes(track.data_size)} / {formatBytes(track.index_size)}
                      </td>
                      <td>
                        <Button
                          size="sm"
                          disabled={track.status !== 'ready'}
                          onClick={async () => saveArtifactBlob(await readRunBrowserTrackBytes(run.run_id, track.artifact_id, generation.generation_id, 'data', { headers: { Range: 'bytes=0-1023' } }), `${track.artifact_id}.range.bin`)}
                        >
                          Range 0–1023
                        </Button>
                      </td>
                      <td>
                        {track.status === 'ready' ? (
                          <a
                            className="button-secondary !min-h-7 !px-2.5 !text-xs inline-flex"
                            href={`/viewer.html?run_id=${encodeURIComponent(run.run_id)}&generation_id=${encodeURIComponent(generation.generation_id)}&artifact_id=${encodeURIComponent(track.artifact_id)}`}
                            target="_blank"
                            rel="noopener noreferrer"
                          >
                            <ExternalLink aria-hidden="true" size={12} /> Open pinned track
                          </a>
                        ) : (
                          <span className="text-xs text-ink-muted">Raw science file remains downloadable</span>
                        )}
                      </td>
                    </tr>
                  ))}
                </tbody>
              </table>
              {bundle.data.session.tracks.length === 0 && (
                <div className="empty-state m-3">
                  <p className="m-0 text-xs">No browser tracks published for this generation. Download raw science artifacts above.</p>
                </div>
              )}
            </div>
          </Panel>

          <Panel>
            <PanelHeader title="Bundle consumers · argv array, not shell text" />
            <div className="grid gap-3 p-3 md:grid-cols-2">
              {bundle.data.handoff.consumers.map((consumer) => (
                <article className="rounded-md border border-border-hairline bg-surface-inset/30 p-3" key={consumer.consumer_id}>
                  <div className="flex items-center justify-between gap-2">
                    <h3 className="m-0 text-sm font-semibold text-ink">{consumer.display_name}</h3>
                    <code className="metric-chip">{consumer.consumer_id}</code>
                  </div>
                  <ol className="code-box mb-0 mt-2 list-inside list-decimal">
                    {consumer.argv.map((arg, index) => <li key={`${index}-${arg}`}>{arg}</li>)}
                  </ol>
                </article>
              ))}
            </div>
          </Panel>
        </>
      )}

      {lifecycleMessage && <p role="status" className="notice m-0">{lifecycleMessage}</p>}

      <Dialog open={lifecycle !== null} onOpenChange={(open) => { if (!open) setLifecycle(null); }}>
        <DialogContent className="p-0 overflow-hidden">
          <div
            className={`border-b px-5 py-3.5 ${
              lifecycle === 'delete'
                ? 'border-status-failed/40 bg-[var(--hw-tint-failed)]'
                : 'border-status-filtered/40 bg-[var(--hw-tint-filtered)]'
            }`}
          >
            <div className="mb-1 flex items-center gap-2">
              {lifecycle === 'delete' ? (
                <AlertOctagon aria-hidden="true" size={16} className="shrink-0 text-status-failed" />
              ) : (
                <ShieldAlert aria-hidden="true" size={16} className="shrink-0 text-status-filtered" />
              )}
              <span
                className={`font-mono text-[11px] font-semibold uppercase tracking-wider ${
                  lifecycle === 'delete' ? 'text-status-failed' : 'text-status-filtered'
                }`}
              >
                {lifecycle === 'delete'
                  ? `Critical Destructive · Plan A${generation?.current ? ' · TARGET IS CURRENT' : ''}`
                  : 'Tier 1 Selective Prune · Immutable Tombstone'}
              </span>
            </div>
            <DialogTitle>
              {lifecycle === 'delete' ? 'Explicit generation deletion (Plan A)' : 'Prune selected artifact roles'}
            </DialogTitle>
          </div>

          <div className="space-y-3.5 p-5">
            <DialogDescription className="text-sm text-ink-muted">
              {lifecycle === 'delete'
                ? 'Automatic cleanup never authorizes this action. CURRENT and Run deletion require explicit human authorization, pins/drain proof and audit.'
                : 'Pruning records an immutable pruned tombstone and never silently rewrites the old manifest.'}
            </DialogDescription>

            {generation && (
              <div className="flex flex-wrap items-center gap-2 rounded-md border border-border-hairline bg-surface-inset/50 px-3 py-2 text-xs">
                <span className="text-ink-muted">Target:</span>
                <code className="metric-chip">{generation.generation_id}</code>
                <span className="metric-chip">{generation.current ? 'CURRENT' : 'Historical'}</span>
                <span className="metric-chip">{generation.retention_policy}</span>
              </div>
            )}

            {lifecycle === 'prune' && (
              <div>
                <label className="label" htmlFor="prune-roles">Comma-separated approved roles</label>
                <input
                  id="prune-roles"
                  className="input font-mono"
                  value={roles}
                  onChange={(event) => setRoles(event.target.value)}
                />
              </div>
            )}

            <div>
              <label className="label" htmlFor="generation-confirmation">Type exact generation ID to authorize</label>
              <input
                id="generation-confirmation"
                className="input font-mono"
                value={confirmation}
                onChange={(event) => setConfirmation(event.target.value)}
                placeholder={generation?.generation_id}
              />
            </div>

            <div className="flex justify-end gap-2 border-t border-border-hairline pt-3">
              <Button onClick={() => setLifecycle(null)}>Cancel</Button>
              <Button
                variant={lifecycle === 'delete' ? 'dangerSolid' : 'danger'}
                disabled={confirmation !== generation?.generation_id || (lifecycle === 'prune' && parsedRoles.length === 0) || lifecyclePending}
                onClick={() => void submitLifecycle()}
              >
                {lifecycle === 'delete' ? 'Authorize exact delete' : 'Authorize role prune'}
              </Button>
            </div>
          </div>
        </DialogContent>
      </Dialog>
    </div>
  );
}
