import { screen } from '@testing-library/react';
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

  it('renders Inspect Readiness link and a genuinely disabled button for unready Packs without bare Unicode', () => {
    renderWithProviders(<PackCatalog data={data} />);
    expect(screen.getByRole('link', { name: 'Inspect Readiness' })).toHaveAttribute('href', '/workflows/pack-unready');
    const disabledBtn = screen.getByRole('button', { name: 'New Run' });
    expect(disabledBtn).toBeDisabled();
    expect(screen.getByText('Missing assets')).toBeInTheDocument();
    expect(screen.queryByText(/[●✕]/)).not.toBeInTheDocument();
  });
});
