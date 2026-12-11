import { lazy, Suspense } from 'react';
import { createBrowserRouter, Navigate, Outlet, useLocation, type RouteObject } from 'react-router-dom';
import { AppShell } from './AppShell';
import { useAuth } from './auth';
import { LoginPage } from '../routes/login';
import { NotFoundPage } from '../routes/not-found';
import { PacksPage } from '../routes/packs';
import { PackDetailPage } from '../routes/packs/detail';
import { RunsPage } from '../routes/runs';
import { RunDetailPage } from '../routes/runs/detail';
import { SystemPage } from '../routes/system';

const NewRunPage = lazy(() => import('../routes/author/new-run').then((module) => ({ default: module.NewRunPage })));

function RequireAuth() {
  const { loading, principal } = useAuth();
  const location = useLocation();
  if (loading) return <div role="status" className="grid min-h-screen place-items-center bg-canvas text-ink-muted">Checking session…</div>;
  if (!principal) return <Navigate to="/login" replace state={{ from: location.pathname }} />;
  return <Outlet />;
}

export const appRoutes: RouteObject[] = [
  { path: '/login', element: <LoginPage /> },
  {
    element: <RequireAuth />,
    children: [{
      path: '/', element: <AppShell />, children: [
        { index: true, element: <Navigate to="/workflows" replace /> },
        { path: 'workflows', element: <PacksPage /> },
        { path: 'workflows/:workflowId', element: <PackDetailPage /> },
        { path: 'workflows/:workflowId/new-run', element: <Suspense fallback={<p role="status" className="panel p-4">Loading route-isolated Schema/YAML authoring…</p>}><NewRunPage /></Suspense> },
        { path: 'runs', element: <RunsPage /> },
        { path: 'runs/:runId', element: <RunDetailPage /> },
        { path: 'system', element: <SystemPage /> },
        { path: '*', element: <NotFoundPage /> },
      ],
    }],
  },
];

export function createAppRouter() {
  return createBrowserRouter(appRoutes);
}
