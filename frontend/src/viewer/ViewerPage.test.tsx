import { render, screen } from '@testing-library/react';
import { afterEach, expect, it, vi } from 'vitest';
import { ViewerPage } from './ViewerPage';

vi.mock('../features/run-artifacts/GenomeBrowserPanel', () => ({ default: ({ runId }: { runId: string }) => <p>Run {runId}</p> }));

afterEach(() => history.replaceState({}, '', '/'));

it('opens a bookmarked run', () => {
  history.replaceState({}, '', '/viewer.html?run=run-1');
  render(<ViewerPage />);
  expect(screen.getByText('Run run-1')).toBeVisible();
});
it('does not fall back to a run when an archive address is incomplete', () => {
  history.replaceState({}, '', '/viewer.html?archive=bad&run=run-1');
  render(<ViewerPage />);
  expect(screen.getByRole('link', { name: 'Runs' })).toHaveAttribute('href', '/runs');
  expect(screen.queryByText('Run run-1')).toBeNull();
});
it('links an unscoped visit to the platform', () => {
  render(<ViewerPage />);
  expect(screen.getByRole('link', { name: 'Runs' })).toHaveAttribute('href', '/runs');
});
