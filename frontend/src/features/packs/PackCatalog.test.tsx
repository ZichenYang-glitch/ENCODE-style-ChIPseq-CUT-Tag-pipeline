import { screen } from '@testing-library/react';
import userEvent from '@testing-library/user-event';
import { describe, expect, it } from 'vitest';
import type { WorkflowListResponse } from '../../api/generated/models';
import { renderWithProviders } from '../../test/test-utils';
import { PackCatalog } from './PackCatalog';

const data: WorkflowListResponse = {
  environment: {
    container_ready: 1,
    container_total: 2,
    isolation_level: 'cgroup_v2',
    cleanup_scope: 'local_controller',
    reference_ready: false,
    intake_root_count: 1,
    issues: [],
  },
  workflows: [
    {
      workflow_id: 'pack-unready',
      name: 'Blocked Pack',
      version: '1.0.0',
      upstream: 'G1 PoC',
      engine: 'local',
      tier: 1,
      ready: false,
      offline_ready: false,
      reference_ready: false,
      hooks: ['validate', 'plan'],
      draft: null,
      readiness_reasons: ['Missing container image'],
    },
  ],
};

describe('PackCatalog readiness controls', () => {
  it('offers inspection without missing-asset warnings or draft actions for read-only Packs', () => {
    const pack = { ...data.workflows[0], readiness_reasons: ['PACK_READ_ONLY'] };
    renderWithProviders(<PackCatalog data={{ ...data, workflows: [pack] }} />);
    expect(screen.getByRole('link', { name: 'Inspect Pack' })).toHaveAttribute('href', '/workflows/pack-unready');
    expect(screen.getByText('Read only')).toBeVisible();
    expect(screen.queryByText(/^(Blocked|Missing assets|PACK_READ_ONLY|New Run)$/)).toBeNull();
  });

  it('offers only inspection for an unready Pack and keeps the underlying checks accessible', async () => {
    renderWithProviders(<PackCatalog data={data} />);
    expect(screen.getByRole('link', { name: 'Inspect Readiness' })).toHaveAttribute('href', '/workflows/pack-unready');
    expect(screen.getAllByRole('link')).toHaveLength(1);
    expect(screen.queryByText(/New Run|Resume Draft/)).toBeNull();
    expect(screen.getByText(/Missing container image/)).toBeVisible();
    await userEvent.click(screen.getByText(/pack-unready · Tier/));
    expect(screen.getByText('Missing assets')).toBeVisible();
    expect(screen.queryByText(/[●✕]/)).not.toBeInTheDocument();
  });

  it('counts and filters runnable workflows independently of the default environment and identical names', async () => {
    const first = { ...data.workflows[0], name: 'Count', readiness_reasons: ['REFERENCE_UNAVAILABLE', 'ISOLATION_UNAVAILABLE'] };
    const second = { ...first, workflow_id: 'other', ready: true, offline_ready: true, reference_ready: true, readiness_reasons: [],
      draft: { sample_count: 2, updated_at: '2026-12-15' } };
    const view = { ...first, workflow_id: 'view', readiness_reasons: ['PACK_READ_ONLY'] };
    renderWithProviders(<PackCatalog data={{ ...data, workflows: [first, second, view] }} />);
    expect(screen.getByRole('status')).toHaveTextContent('1 of 3 ready');
    expect(screen.getByText(/Required reference data is unavailable/)).toHaveTextContent('Process isolation is unavailable');
    expect(screen.getByLabelText('Environment readiness')).toHaveTextContent('Environment for pack-unready');
    await userEvent.click(screen.getByRole('switch', { name: 'Ready only' }));
    expect(screen.getByRole('status')).toHaveTextContent('1 of 1 ready');
    expect(screen.getByRole('article')).toHaveTextContent('2 records');
    expect(screen.getByRole('link', { name: 'Resume Draft' })).toHaveAttribute('href', '/workflows/other/new-run');
    expect(screen.getByLabelText('Environment readiness')).toHaveTextContent('Environment for pack-unready');
  });
});
