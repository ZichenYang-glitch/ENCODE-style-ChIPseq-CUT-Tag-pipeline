import { useQuery } from '@tanstack/react-query';
import { getViewerConfig } from '../api/generated/artifacts/artifacts';

export const RUN_ID = /^[A-Za-z0-9][A-Za-z0-9_.-]{0,127}$/;

function viewerHref(configured: string | null | undefined, runId: string): string | null {
  if (!configured || !/^https?:\/\/[^/\s\\?#@]+(?:\/[^\s\\?#]*)?$/i.test(configured)) return null;

  if (!RUN_ID.test(runId)) return null;

  try {
    const url = new URL(configured);
    // Authentication cookies are host-wide, including across ports.
    if (url.hostname.replace(/\.$/, '') === window.location.hostname.replace(/\.$/, '')) return null;
    // Only public identifiers enter the fragment. The first HTTP request carries no track context.
    url.hash = new URLSearchParams({ run: runId }).toString();
    return url.href;
  } catch {
    return null;
  }
}

export function ExternalViewerLink({ runId }: { runId: string }) {
  const config = useQuery({
    queryKey: ['viewer-config'],
    queryFn: ({ signal }) => getViewerConfig({ signal }),
    retry: false,
  });
  const href = config.isSuccess ? viewerHref(config.data.viewer_url, runId) : null;
  if (!href) return null;
  return (
    <a className="text-[var(--color-link)] underline" href={href}
      target="_blank" rel="noopener noreferrer" referrerPolicy="no-referrer">
      Open in external viewer
    </a>
  );
}
