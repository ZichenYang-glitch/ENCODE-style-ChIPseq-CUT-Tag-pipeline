import { useEffect, useMemo, useState } from 'react';
import { useQuery, useQueryClient } from '@tanstack/react-query';
import { Download, ExternalLink, Trash2 } from 'lucide-react';
import { downloadRunArtifact, getRunGenerationHandoff, listRunArtifacts, listRunGenerations, listRunQcMetrics } from '../../api/generated/runs/runs';
import { getRunBrowserSession, readRunBrowserTrackBytes } from '../../api/generated/viewer/viewer';
import type { RunRecord } from '../../api/generated/models';
import { ApiError } from '../../api/fetcher';
import { csrfHeader } from '../../api/authClient';
import { saveArtifactBlob } from '../../domain/handoff/artifactDownload';
import { downloadCanonicalBytes, verifyCanonicalBytes, type CanonicalVerification } from '../../domain/handoff/canonicalVerify';
import { GenerationPinBanner } from '../../components/scientific/GenerationPinBanner';
import { StatusPill } from '../../components/scientific/StatusPill';
import { Button } from '../../components/ui/button';
import { Dialog, DialogContent, DialogDescription, DialogTitle } from '../../components/ui/dialog';
import { Panel, PanelHeader } from '../../components/ui/panel';
import { useAgentContext } from '../../app/agent-context';

export function HandoffWorkbench({ run }: { run: RunRecord }) {
  const generations = useQuery({ queryKey: ['generations', run.run_id], queryFn: () => listRunGenerations(run.run_id) });
  const [generationId, setGenerationId] = useState('');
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
      if (handoff.generation_id !== generationId || artifacts.generation_id !== generationId ||
          qc.generation_id !== generationId || session.generation_id !== generationId ||
          session.tracks.some((track) => track.generation_id !== generationId) ||
          artifacts.artifacts.some((artifact) => artifact.generation_id !== generationId)) {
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
    if (generation && bundle.data) setGrant({ kind: 'bundle', run_id: run.run_id, generation_id: generation.generation_id, manifest_sha256: generation.manifest_sha256 });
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
      setLifecycleMessage(isDelete ? 'Explicit deletion accepted; audit/tombstone is authoritative.' : 'Role pruning accepted; immutable pruned tombstone recorded without rewriting the old manifest.');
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
  if (generations.isPending) return <p role="status">Loading immutable generations…</p>;
  if (generations.isError) return <p role="alert" className="notice notice-error">Generation inventory unavailable.</p>;
  return (
    <div className="space-y-3" data-testid="handoff-workbench">
      <section className="panel flex flex-wrap items-end justify-between gap-2 p-3"><div><label className="label" htmlFor="generation-select">Generation pin · never auto-fallback</label><select id="generation-select" className="input min-w-72" value={generationId} onChange={(event) => { setGenerationId(event.target.value); setLifecycleMessage(null); }}><option value="">Select generation…</option>{generations.data.generations.map((item) => <option key={item.generation_id} value={item.generation_id}>{item.generation_id} · {item.state}{item.current ? ' · CURRENT' : ''}</option>)}</select></div>{generation && !gone && generation.state !== 'deleted' && <div className="flex gap-2"><Button size="sm" onClick={() => setLifecycle('prune')}>Prune by role…</Button><Button size="sm" variant="danger" onClick={() => setLifecycle('delete')}><Trash2 aria-hidden="true" size={13} /> Explicit delete…</Button></div>}</section>
      {gone && generation && <section role="alert" className="panel border-status-failed p-6 text-center"><StatusPill status="FAILED" label="410 GONE — Generation Reclaimed" /><h2 className="text-base">Tombstone for {generation.generation_id}</h2><p className="text-sm text-ink-muted">This historical generation was pruned or reclaimed. Its identity is preserved; the workbench did not jump to CURRENT.</p>{generations.data.current_generation_id && generations.data.current_generation_id !== generation.generation_id && <Button onClick={() => setGenerationId(generations.data.current_generation_id ?? '')}>Return explicitly to CURRENT</Button>}</section>}
      {!gone && bundle.isError && <p role="alert" className="notice notice-error">{bundle.error instanceof Error && bundle.error.message === 'GENERATION_IDENTITY_MISMATCH' ? 'A response pinned to the wrong generation was rejected.' : 'Bundle data unavailable; no alternate generation was substituted.'}</p>}
      {!gone && !bundle.isError && generation && generation.state !== 'deleted' && bundle.data && <>
        <GenerationPinBanner generation={generation} />
        <Panel><PanelHeader title="Canonical Vault · original server bytes" actions={<div className="flex items-center gap-2">{verification?.status === 'verified' && <StatusPill status="SUCCEEDED" label="SHA-256 Verified" />}{verification?.status === 'mismatch' && <StatusPill status="FAILED" label="SHA-256 Mismatch" />}{verification?.status === 'unavailable' && <StatusPill status="UNKNOWN" label="Not verified in this browser" />}<Button size="sm" onClick={() => void navigator.clipboard.writeText(bundle.data.handoff.bundle_json)}>Copy canonical JSON</Button><Button size="sm" onClick={() => downloadCanonicalBytes(bundle.data.handoff.bundle_json, generation.generation_id)}><Download aria-hidden="true" size={13} /> Download original</Button></div>}><p className="m-0 font-mono text-xs text-ink-muted">bundle_json_sha256={bundle.data.handoff.bundle_json_sha256}</p></PanelHeader><pre className="code-box m-3 max-h-80">{bundle.data.handoff.bundle_json}</pre></Panel>
        <Panel><PanelHeader title="QC reconciliation · matrix headers are membership truth" /><div className="grid grid-cols-2 gap-2 p-3 md:grid-cols-4">{Object.entries(qcGroups).map(([key, count]) => <div className="rounded-md border border-border-hairline p-3" key={key}><span className="text-xs text-ink-muted">{key}</span><strong className="metric block text-xl">{count}</strong></div>)}</div><div className="px-3 pb-3"><p className="notice">Warnings are not matrix exclusions. Missing measurements show <code>missing/not_applicable + reason_code</code>, never zero.</p>{qcGroups.unknown > 0 && <p className="notice notice-warning">unknown &gt; 0 · Ready handoff is blocked regardless of presentation.</p>}<p className="text-xs text-ink-muted">Actual matrix columns: <code className="metric">{bundle.data.qc.matrix_columns.join(', ') || 'none'}</code></p></div></Panel>
        <Panel><PanelHeader title="Artifact Inventory · same immutable generation" /><div className="overflow-auto"><table className="data-table min-w-[64rem]"><thead><tr><th>Role</th><th>Entity</th><th>Unit</th><th>Scaling</th><th>Protocol</th><th>File</th><th>Bytes</th><th>Action</th></tr></thead><tbody>{bundle.data.artifacts.artifacts.map((artifact) => <tr key={artifact.artifact_id}><td>{artifact.role}</td><td>{artifact.entity_level}</td><td>{artifact.unit}</td><td>{artifact.scaling}</td><td>{artifact.protocol}</td><td>{artifact.filename}<span className="block font-mono text-[10px] text-ink-muted">{artifact.artifact_id}</span></td><td className="metric text-right">{artifact.size_bytes}</td><td><Button size="sm" onClick={async () => saveArtifactBlob(await downloadRunArtifact(run.run_id, artifact.artifact_id, { generation_id: generation.generation_id }), artifact.filename)}><Download aria-hidden="true" size={12} /> Download</Button></td></tr>)}</tbody></table></div></Panel>
        <Panel><PanelHeader title="Track Inventory · Range + controlled ExternalViewerLink" /><div className="overflow-auto"><table className="data-table min-w-[56rem]"><thead><tr><th>Track</th><th>Status</th><th>Reason</th><th>Data / index bytes</th><th>Range</th><th>Viewer</th></tr></thead><tbody>{bundle.data.session.tracks.map((track) => <tr key={track.artifact_id}><td>{track.name}<span className="block font-mono text-[10px] text-ink-muted">{track.format} · {track.artifact_id}</span></td><td><StatusPill status={track.status === 'ready' ? 'READY' : track.status === 'deferred' ? 'DEFERRED' : track.status === 'source_too_large' ? 'SOURCE_TOO_LARGE' : 'UNINDEXABLE'} /></td><td><code>{track.reason_code ?? '—'}</code></td><td className="metric">{track.data_size} / {track.index_size ?? '—'}</td><td><Button size="sm" disabled={track.status !== 'ready'} onClick={async () => saveArtifactBlob(await readRunBrowserTrackBytes(run.run_id, track.artifact_id, generation.generation_id, 'data', { headers: { Range: 'bytes=0-1023' } }), `${track.artifact_id}.range.bin`)}>Range 0–1023</Button></td><td>{track.status === 'ready' ? <a className="button-secondary inline-flex" href={`/viewer.html?run_id=${encodeURIComponent(run.run_id)}&generation_id=${encodeURIComponent(generation.generation_id)}&artifact_id=${encodeURIComponent(track.artifact_id)}`} target="_blank" rel="noopener noreferrer"><ExternalLink aria-hidden="true" size={12} /> Open pinned track</a> : <span className="text-xs text-ink-muted">Raw science file remains downloadable</span>}</td></tr>)}</tbody></table></div></Panel>
        <Panel><PanelHeader title="Bundle consumers · argv array, not shell text" /><div className="grid gap-2 p-3 md:grid-cols-2">{bundle.data.handoff.consumers.map((consumer) => <article className="rounded-md border border-border-hairline p-3" key={consumer.consumer_id}><h3 className="mt-0 text-sm">{consumer.display_name}</h3><p className="font-mono text-xs text-ink-muted">{consumer.consumer_id}</p><ol className="code-box mb-0 list-inside list-decimal">{consumer.argv.map((arg, index) => <li key={`${index}-${arg}`}>{arg}</li>)}</ol></article>)}</div></Panel>
      </>}
      {lifecycleMessage && <p role="status" className="notice">{lifecycleMessage}</p>}
      <Dialog open={lifecycle !== null} onOpenChange={(open) => { if (!open) setLifecycle(null); }}><DialogContent><DialogTitle>{lifecycle === 'delete' ? 'Explicit generation deletion (Plan A)' : 'Prune selected artifact roles'}</DialogTitle><DialogDescription className="mt-2 text-sm text-ink-muted">{lifecycle === 'delete' ? 'Automatic cleanup never authorizes this action. CURRENT and Run deletion require explicit human authorization, pins/drain proof and audit.' : 'Pruning records an immutable pruned tombstone and never silently rewrites the old manifest.'}</DialogDescription>{lifecycle === 'prune' && <div className="mt-3"><label className="label" htmlFor="prune-roles">Comma-separated approved roles</label><input id="prune-roles" className="input font-mono" value={roles} onChange={(event) => setRoles(event.target.value)} /></div>}<div className="mt-3"><label className="label" htmlFor="generation-confirmation">Type exact generation ID to authorize</label><input id="generation-confirmation" className="input font-mono" value={confirmation} onChange={(event) => setConfirmation(event.target.value)} placeholder={generation?.generation_id} /></div><div className="mt-4 flex justify-end gap-2"><Button onClick={() => setLifecycle(null)}>Cancel</Button><Button variant="danger" disabled={confirmation !== generation?.generation_id || (lifecycle === 'prune' && parsedRoles.length === 0) || lifecyclePending} onClick={() => void submitLifecycle()}>{lifecycle === 'delete' ? 'Authorize exact delete' : 'Authorize role prune'}</Button></div></DialogContent></Dialog>
    </div>
  );
}
