import { Link } from 'react-router-dom';

export function NotFoundPage() {
  return <section className="panel mx-auto mt-12 max-w-lg p-6 text-center"><h1 className="text-lg">Route not found</h1><p className="text-ink-muted">Legacy Catalog, Projects, Artifacts and Configuration Drafts routes are retired.</p><Link className="button-primary inline-flex" to="/workflows">Return to Packs</Link></section>;
}
