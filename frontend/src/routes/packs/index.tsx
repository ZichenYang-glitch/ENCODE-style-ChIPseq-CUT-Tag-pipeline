import { useQuery } from '@tanstack/react-query';
import { listWorkflows } from '../../api/generated/workflows/workflows';
import { PackCatalog } from '../../features/packs/PackCatalog';

export function PacksPage() {
  const query = useQuery({ queryKey: ['workflows'], queryFn: () => listWorkflows(), refetchOnMount: 'always' });
  if (query.isPending) {
    return (
      <div role="status" className="space-y-3">
        <div className="panel p-3.5"><div className="skeleton-bar w-72" /></div>
        <div className="grid gap-3 xl:grid-cols-2">
          <div className="panel space-y-3 p-4"><div className="skeleton-bar w-48" /><div className="skeleton-bar h-16 w-full" /></div>
          <div className="panel space-y-3 p-4"><div className="skeleton-bar w-48" /><div className="skeleton-bar h-16 w-full" /></div>
        </div>
        <p className="m-0 text-xs text-ink-muted">Loading Pack inventory and readiness…</p>
      </div>
    );
  }
  if (query.isError) return <p role="alert" className="notice notice-error">Pack inventory unavailable. No launch action was attempted.</p>;
  return <PackCatalog data={query.data} />;
}
