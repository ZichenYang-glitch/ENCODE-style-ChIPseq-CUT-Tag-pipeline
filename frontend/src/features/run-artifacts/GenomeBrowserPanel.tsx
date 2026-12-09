import { useMutation, useQuery, useQueryClient } from '@tanstack/react-query';
import { getReadRunBrowserTrackBytesUrl, getRunBrowserSession, prepareRunBrowserTrack } from '../../api/generated/artifacts/artifacts';
import type { BrowserTrackResponse } from '../../api/generated/models';
import { sameOriginApiUrl } from '../../api/archiveScope';
import { Button } from '../../components/Button';
import { ExternalViewerLink, RUN_ID } from '../../viewer/ExternalViewerLink';
import { isValidArtifactGeneration, isValidArtifactId } from './artifactState';

function TrackRow({ track, runId, generation }: {
  track: BrowserTrackResponse; runId: string; generation: string | null;
}) {
  const client = useQueryClient();
  const identityValid = isValidArtifactGeneration(generation) && isValidArtifactId(track.artifact_id)
    && /^artifactrev-[0-9a-f]{64}$/.test(track.revision);
  const bytesPath = identityValid
    ? getReadRunBrowserTrackBytesUrl(runId, track.artifact_id, generation, track.revision) : null;
  const dataUrl = track.preparation === 'ready' && bytesPath && track.content_path === bytesPath
    ? sameOriginApiUrl(bytesPath) : null;
  const indexUrl = dataUrl && track.index_path === bytesPath + '.tbi'
    ? sameOriginApiUrl(track.index_path) : null;
  const prepare = useMutation({
    mutationFn: (currentGeneration: string) => prepareRunBrowserTrack(runId, track.artifact_id, {
      generation: currentGeneration, revision: track.revision,
    }),
    onSuccess: () => client.invalidateQueries({ queryKey: ['browser-session', runId] }),
  });
  return (
    <li className="space-y-1 border-t border-[var(--color-border)] py-2">
      <h4 className="font-medium">{track.label}</h4>
      <p>{track.name} · {track.role} · {track.source_form}</p>
      <p>Source format: {track.track_type}</p>
      <p>{track.detail}</p>
      <p>Preparation: {track.preparation.replace(/_/g, ' ')}</p>
      {track.preparation === 'needed' && identityValid && (
        <Button variant="secondary" disabled={prepare.isPending} onClick={() => prepare.mutate(generation)}>
          {prepare.isPending ? 'Preparing…' : 'Prepare track'}
        </Button>
      )}
      {prepare.isError && <p role="alert">Track preparation failed. Refresh the track list and try again.</p>}
      {dataUrl && track.content_format && <p>Download format: {track.content_format}</p>}
      <div className="flex gap-3 text-[var(--color-link)] underline">
        {dataUrl && <a href={dataUrl} download>Download data</a>}
        {indexUrl && <a href={indexUrl} download>Download index</a>}
      </div>
    </li>
  );
}

export default function GenomeBrowserPanel({ runId, expectedGeneration }: {
  runId: string; expectedGeneration?: string | null;
}) {
  const session = useQuery({
    queryKey: ['browser-session', runId],
    queryFn: ({ signal }) => getRunBrowserSession(runId, { signal }),
    enabled: RUN_ID.test(runId),
    retry: false,
  });
  if (!RUN_ID.test(runId)) return <p role="alert">Invalid run identifier.</p>;
  if (session.isPending) return <p role="status">Loading tracks…</p>;
  const data = session.data;
  if (session.isError || !data?.ok || data.run_id !== runId) {
    return <p role="alert">Could not load tracks. <button onClick={() => void session.refetch()}>Retry</button></p>;
  }
  if (expectedGeneration && expectedGeneration !== data.artifact_generation) {
    return <p role="alert">The artifact generation has changed. Refresh the run to see its current tracks.</p>;
  }
  return (
    <section aria-label="Run tracks" className="space-y-2 text-sm">
      <h3 className="text-base font-semibold">Run tracks</h3>
      <p>Reference: {data.reference.assembly_label ?? data.reference.status}</p>
      <ExternalViewerLink scope={{ run: runId }} />
      <button type="button" className="block underline" onClick={() => void session.refetch()}>Refresh tracks</button>
      {!data.tracks.length && !data.unavailable.length && <p>This run has no tracks.</p>}
      <ul>{data.tracks.map(track => (
        <TrackRow key={JSON.stringify([runId, data.artifact_generation, track.artifact_id, track.revision])}
          runId={runId} generation={data.artifact_generation} track={track} />
      ))}</ul>
      {data.unavailable.map(item => <p key={item.artifact_id}>{item.name} · Unavailable: {item.detail}</p>)}
    </section>
  );
}
