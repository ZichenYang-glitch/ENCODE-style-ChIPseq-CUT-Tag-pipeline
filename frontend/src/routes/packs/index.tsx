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
        <p className="m-0 text-xs text-ink-muted">Loading workflows…</p>
      </div>
    );
  }
  if (query.isError) return <p role="alert" className="notice notice-error">Workflows unavailable.</p>;
  if (!query.data.workflows.length) return (
    <section className="space-y-5">
      <h1>Workflows</h1>
      <p className="notice">No workflows are listed. Ask your site administrator to register a workflow.</p>
    </section>
  );
  return <PackCatalog data={query.data} />;
}
