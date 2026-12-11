import { useQuery } from '@tanstack/react-query';
import { listWorkflows } from '../../api/generated/workflows/workflows';
import { PackCatalog } from '../../features/packs/PackCatalog';

export function PacksPage() {
  const query = useQuery({ queryKey: ['workflows'], queryFn: () => listWorkflows() });
  if (query.isPending) return <p role="status" className="panel p-4">Loading Pack inventory and readiness…</p>;
  if (query.isError) return <p role="alert" className="notice notice-error">Pack inventory unavailable. No launch action was attempted.</p>;
  return <PackCatalog data={query.data} />;
}
