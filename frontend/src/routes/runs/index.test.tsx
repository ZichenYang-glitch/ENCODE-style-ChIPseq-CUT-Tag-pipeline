import { screen } from '@testing-library/react';
import userEvent from '@testing-library/user-event';
import { Outlet, Route, Routes } from 'react-router-dom';
import { expect, it } from 'vitest';
import { renderWithProviders } from '../../test/test-utils';
import { RunsPage } from './index';

const workflow = { workflow_id: 'alpha', name: 'Atlas', ready: true, version: '3' };
const published = { workflow_id: 'alpha', run_id: 'A', state: 'succeeded', updated_at: '2026-01-01' };
function open(runs: typeof published[] = []) {
  const workflows = [workflow, { ...workflow, workflow_id: 'preview', name: 'Preview', review_only: true }];
  renderWithProviders(
    <Routes>
      <Route element={<Outlet context={{ workflows, runs }} />}>
        <Route index element={<RunsPage />} />
      </Route>
    </Routes>
  );
}

it('offers only runnable workflows on first use and keeps browsing separate from drafting', () => {
  open();
  expect(screen.getByRole('link', { name: /Atlas/ })).toHaveAttribute('href', '/workflows/alpha');
  expect(screen.getByRole('link', { name: 'Browse workflows' })).toHaveAttribute('href', '/workflows');
  expect(screen.queryByText('Preview')).toBeNull();
});

it('routes published runs to results and preserves evidence and failure copy in search', async () => {
  open([published, { ...published, run_id: 'B', state: 'verification_failed' }]);
  expect(screen.getByRole('link', { name: /Results published/ })).toHaveAttribute('href', '/runs/A?view=handoff');
  await userEvent.type(screen.getByRole('searchbox'), 'verification');
  expect(screen.getByRole('listitem')).toHaveTextContent('Results from this run were not published.');
  expect(screen.getByRole('link', { name: /Verification failed/ })).toHaveAttribute('href', '/runs/B?view=evidence');
});

it('keeps IDs searchable and adds short hints only when the name and displayed time coincide', async () => {
  open([
    { ...published, run_id: 'test-run-123456' },
    { ...published, run_id: 'test-run-654321' },
    { ...published, run_id: 'test-run-distinct', updated_at: '2026-01-02' },
  ]);
  expect(screen.getByRole('list')).not.toHaveTextContent('test-run');
  expect(screen.getByText('…123456')).toBeVisible();
  expect(screen.getByText('…654321')).toBeVisible();
  await userEvent.type(screen.getByRole('searchbox'), 'test-run-distinct');
  expect(screen.getByRole('listitem')).toHaveTextContent('Atlas');
  expect(screen.getByRole('link', { name: /Results published/ })).toHaveAttribute('href', '/runs/test-run-distinct?view=handoff');
});
