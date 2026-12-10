import GenomeBrowserPanel from '../features/run-artifacts/GenomeBrowserPanel';
import { RUN_ID } from './ExternalViewerLink';

export function ViewerPage() {
  const params = new URLSearchParams(window.location.search);
  const runs = params.getAll('run');
  const archiveBookmark = ['project', 'experiment', 'archive'].some((key) => params.has(key));
  let body;
  if (!archiveBookmark && runs.length === 1 && RUN_ID.test(runs[0])) {
    body = <GenomeBrowserPanel runId={runs[0]} />;
  } else {
    body = <p>Choose a track from <a href="/runs" className="underline">Runs</a>.</p>;
  }
  return <main className="min-h-screen space-y-3 bg-[var(--color-bg)] p-4 text-[var(--color-text)]">{body}</main>;
}
