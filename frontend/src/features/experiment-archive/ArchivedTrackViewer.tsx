import { useQuery } from '@tanstack/react-query';
import { catalogGetArchivedTrack, type ArchivedTrack } from '../../api/archivedTracks';
import { sameOriginApiUrl } from '../../api/archiveScope';
import { catalogReadArchivedTrackContent, catalogReadArchivedTrackIndex } from '../../api/generated/catalog/catalog';
import { ExternalViewerLink } from '../../viewer/ExternalViewerLink';
import { ArchivedTrackFacts } from './ArchivedTrackFacts';
import { archivedContentPath, archivedIndexPath, archivedTrackDataProps, archiveErrorCopy, archiveErrorFromUnknown, type ArchiveViewerRequest } from './archiveView';

function ArchivedDownloads({ track }: { track: ArchivedTrack }) {
  const { project_id: project, experiment_id: experiment, archive_version_id: archive } = track;
  const dataUrl = sameOriginApiUrl(archivedContentPath(track));
  const indexPath = archivedIndexPath(track);
  const indexUrl = indexPath && sameOriginApiUrl(indexPath);
  const valid = dataUrl !== null && (!track.has_index || indexUrl !== null);
  const availability = useQuery({
    queryKey: ['archived-track-bytes', dataUrl, indexUrl],
    enabled: valid,
    retry: false,
    queryFn: async ({ signal }) => {
      const options = { signal, headers: { Range: 'bytes=0-0' }, mode: 'same-origin', redirect: 'error' } as const;
      await catalogReadArchivedTrackContent(project, experiment, archive, options);
      if (track.has_index) await catalogReadArchivedTrackIndex(project, experiment, archive, options);
      return true;
    },
  });

  if (!valid) return <p role="alert">Archived tracks must be downloaded from this site.</p>;
  if (availability.isPending) return <p role="status">Checking the archived copy…</p>;
  if (availability.isError) return <p role="alert">{archiveErrorFromUnknown(availability.error).message}</p>;
  return (
    <>
      <p>Preparation: ready (sealed)</p>
      <div className="flex gap-3 text-[var(--color-link)] underline">
        <a href={dataUrl} download>Download data</a>
        {indexUrl && <a href={indexUrl} download>Download index</a>}
      </div>
      <ExternalViewerLink scope={{ project, experiment, archive }} />
    </>
  );
}

export function ArchivedTrackViewer({ request }: { request: ArchiveViewerRequest }) {
  const ready = request.kind === 'ready' ? request : null;
  const descriptor = useQuery({
    queryKey: ['archived-track', ready?.projectId, ready?.experimentId, ready?.archiveVersionId],
    enabled: ready !== null,
    retry: false,
    queryFn: ({ signal }) => {
      if (!ready) throw new Error('Missing archive identifiers.');
      return catalogGetArchivedTrack(ready.projectId, ready.experimentId, ready.archiveVersionId, { signal });
    },
  });
  if (!ready) return <p role="alert">{archiveErrorCopy('archive_invalid').message}</p>;
  if (descriptor.isPending) return <p role="status">Loading archived track…</p>;
  if (descriptor.isError) return <p role="alert">{archiveErrorFromUnknown(descriptor.error).message}</p>;
  const track = descriptor.data;
  if (track.archive_version_id !== ready.archiveVersionId || track.project_id !== ready.projectId || track.experiment_id !== ready.experimentId) {
    return <p role="alert">{archiveErrorCopy('archive_version_conflict').message}</p>;
  }
  return (
    <article className="space-y-3" data-testid="archived-track-viewer" {...archivedTrackDataProps(track)}>
      <h1 className="text-lg font-semibold">Archived track</h1>
      <ArchivedTrackFacts track={track} />
      <ArchivedDownloads track={track} />
    </article>
  );
}
