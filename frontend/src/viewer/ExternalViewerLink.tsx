import { useQuery } from '@tanstack/react-query';
import { getViewerConfig } from '../api/generated/artifacts/artifacts';
import { ARCHIVE_VERSION_ID, EXPERIMENT_ID, PROJECT_ID } from '../api/archiveScope';

export const RUN_ID = /^[A-Za-z0-9][A-Za-z0-9_.-]{0,127}$/;

type ViewerScope = { run: string } | { project: string; experiment: string; archive: string };

function viewerHref(configured: string | null | undefined, scope: ViewerScope): string | null {
  if (!configured || !/^https?:\/\/[^/\s\\?#@]+(?:\/[^\s\\?#]*)?$/i.test(configured)) return null;
  if ('run' in scope ? !RUN_ID.test(scope.run) : !(
    PROJECT_ID.test(scope.project) && EXPERIMENT_ID.test(scope.experiment) && ARCHIVE_VERSION_ID.test(scope.archive)
  )) return null;

  try {
    const url = new URL(configured);
    // Only public identifiers enter the fragment. The first HTTP request carries no track context.
    url.hash = new URLSearchParams(scope).toString();
    return url.href;
  } catch {
    return null;
  }
}

export function ExternalViewerLink({ scope }: { scope: ViewerScope }) {
  const config = useQuery({
    queryKey: ['viewer-config'],
    queryFn: ({ signal }) => getViewerConfig({ signal }),
    retry: false,
  });
  const href = config.isSuccess ? viewerHref(config.data.viewer_url, scope) : null;
  if (!href) return null;
  return (
    <a className="text-[var(--color-link)] underline" href={href}
      target="_blank" rel="noopener noreferrer" referrerPolicy="no-referrer">
      Open in external viewer
    </a>
  );
}
