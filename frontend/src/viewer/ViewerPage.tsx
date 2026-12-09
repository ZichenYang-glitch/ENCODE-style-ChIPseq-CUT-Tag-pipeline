import { ArchivedTrackViewer } from '../features/experiment-archive/ArchivedTrackViewer';
import { archiveViewerRequest } from '../features/experiment-archive/archiveView';
import GenomeBrowserPanel from '../features/run-artifacts/GenomeBrowserPanel';
import { RUN_ID } from './ExternalViewerLink';

export function ViewerPage() {
  const archive = archiveViewerRequest(window.location.search);
  const runs = new URLSearchParams(window.location.search).getAll('run');
  let body;
  if (archive.kind !== 'absent') {
    body = <ArchivedTrackViewer request={archive} />;
  } else if (runs.length === 1 && RUN_ID.test(runs[0])) {
    body = <GenomeBrowserPanel runId={runs[0]} />;
  } else {
    body = <p>Choose a track from <a href="/runs" className="underline">Runs</a> or the <a href="/catalog" className="underline">experiment catalog</a>.</p>;
  }
  return <main className="min-h-screen space-y-3 bg-[var(--color-bg)] p-4 text-[var(--color-text)]">{body}</main>;
}
