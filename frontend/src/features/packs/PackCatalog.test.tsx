import { screen, within } from '@testing-library/react';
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
  it('keeps a legacy preview neutral when the catalog omits the Pack restriction and outputs', async () => {
    const pack = { ...data.workflows[0], engine: 'nextflow', readiness_reasons: ['PACK_READ_ONLY'] };
    renderWithProviders(<PackCatalog data={{ ...data, workflows: [pack] }} />);
    expect(screen.getByRole('link', { name: 'Inspect Pack' })).toHaveAttribute('href', '/workflows/pack-unready');
    expect(screen.getByText('Read only')).toBeVisible();
    expect(screen.queryByText(/^(Blocked|Missing assets|PACK_READ_ONLY|New Run)$/)).toBeNull();
    expect(screen.queryByLabelText('Environment readiness')).toBeNull();
    await userEvent.click(screen.getByText(/Administrator preview/));
    expect(screen.getByText(/Review-only Packs require a separate execution version/)).toBeVisible();
    expect(screen.getByText('helixweave pack install PACK --config SITE')).toBeVisible();
    expect(screen.queryByText(/The site lists this Pack|This Pack is for review/)).toBeNull();
    await userEvent.click(screen.getByText('Details and outputs'));
    expect(screen.getByText(/Not listed here/)).toBeVisible();
  });

  it('distinguishes a catalog restriction from a Pack prohibition without offering either a draft', async () => {
    const catalog = { ...data.workflows[0], name: 'Count', engine: 'nextflow', review_only: false, qc_metric_count: 0, readiness_reasons: ['PACK_READ_ONLY'],
      declared_roles: ['sample_count', 'total'] };
    const review = { ...catalog, workflow_id: 'review', review_only: true, ready: true, readiness_reasons: [],
      draft: { sample_count: 7, updated_at: '2026-12-16' }, declared_roles: ['hidden', '/private/path'] };
    renderWithProviders(<PackCatalog data={{ ...data, workflows: [catalog, review] }} />);
    const [site, pack] = screen.getAllByRole('article').map(article => within(article));
    expect(screen.getByRole('status')).toHaveTextContent('0 of 2 ready');
    expect(site.getByText(/The site lists this Pack for preview only/)).toBeVisible();
    await userEvent.click(site.getByText(/Administrator preview/));
    expect(site.getByText('helixweave pack install PACK --config SITE')).toBeVisible();
    expect(site.getByText(/this Pack with its current directory/)).toBeVisible();
    expect(pack.getByText(/This Pack is for review and cannot run/)).toHaveTextContent('separate execution version');
    expect(pack.queryByText(/pack install|7 records/)).toBeNull();
    expect(screen.getAllByRole('link', { name: 'Inspect Pack' })).toHaveLength(2);
    expect(screen.queryByRole('link', { name: /New Run|Resume Draft/ })).toBeNull();
    await userEvent.click(site.getByText('Details and outputs'));
    await userEvent.click(pack.getByText('Details and outputs'));
    expect(site.getByText('sample_count, total')).toBeVisible();
    expect(site.getByText('No structured QC metrics declared')).toBeVisible();
    expect(pack.getByText(/Not listed here/)).toBeVisible();
    expect(pack.queryByText(/hidden|private|sample_count/)).toBeNull();
  });

  it('omits the Nextflow install command for other drivers', () => {
    const pack = { ...data.workflows[0], review_only: false, declared_roles: [], readiness_reasons: ['PACK_READ_ONLY'] };
    renderWithProviders(<PackCatalog data={{ ...data, workflows: [pack] }} />);
    expect(screen.getByText(/compatible execution version/)).toBeVisible();
    expect(screen.getByText('No public outputs declared.')).toBeInTheDocument();
    expect(screen.queryByText(/pack install/)).toBeNull();
  });

  it('allows drafting while only the reference is missing, without counting the workflow as ready', async () => {
    const pending = { ...data.workflows[0], offline_ready: true, readiness_reasons: ['REFERENCE_UNAVAILABLE'] };
    const saved = { ...pending, workflow_id: 'saved', draft: { sample_count: 2, updated_at: '2026-12-15' } };
    const blocked = { ...pending, workflow_id: 'blocked', readiness_reasons: ['REFERENCE_UNAVAILABLE', 'ISOLATION_UNAVAILABLE'] };
    renderWithProviders(<PackCatalog data={{ ...data, workflows: [pending, saved, blocked] }} />);
    expect(screen.getByRole('status')).toHaveTextContent('0 of 3 ready');
    expect(screen.getByRole('link', { name: 'Start a draft' })).toHaveAttribute('href', '/workflows/pack-unready/new-run');
    expect(screen.getByRole('link', { name: 'Resume draft' })).toHaveAttribute('href', '/workflows/saved/new-run');
    expect(screen.getAllByText(/register and bind a compatible reference/)).toHaveLength(2);
    await userEvent.click(screen.getByRole('switch', { name: 'Ready only' }));
    expect(screen.queryByRole('article')).toBeNull();
  });

  it('offers only inspection for an unready Pack and keeps the underlying checks accessible', async () => {
    renderWithProviders(<PackCatalog data={data} />);
    expect(screen.getByRole('link', { name: 'Inspect Readiness' })).toHaveAttribute('href', '/workflows/pack-unready');
    expect(screen.getAllByRole('link')).toHaveLength(1);
    expect(screen.queryByText(/New Run|Resume Draft/)).toBeNull();
    expect(screen.getByText(/Missing container image/)).toBeVisible();
    await userEvent.click(screen.getByText('Details and outputs'));
    expect(screen.getByText('Missing assets')).toBeVisible();
    expect(screen.queryByText(/[●✕]/)).not.toBeInTheDocument();
  });

  it('shows short hints for identical name and version while keeping full IDs in search and details', async () => {
    const first = { ...data.workflows[0], workflow_id: 'example-123456' };
    const second = { ...first, workflow_id: 'example-654321' };
    renderWithProviders(<PackCatalog data={{ ...data, workflows: [first, second] }} />);
    expect(screen.getByText('…123456')).toBeVisible();
    expect(screen.getByText('…654321')).toBeVisible();
    expect(screen.getByText(second.workflow_id)).not.toBeVisible();
    await userEvent.type(screen.getByLabelText('Search workflows'), second.workflow_id);
    expect(screen.getByRole('article')).toHaveTextContent('…654321');
    await userEvent.click(screen.getByText('Details and outputs'));
    expect(screen.getByText(second.workflow_id)).toBeVisible();
  });

  it('counts and filters runnable workflows independently of the default environment and identical names', async () => {
    const first = { ...data.workflows[0], name: 'Count', readiness_reasons: ['REFERENCE_UNAVAILABLE', 'ISOLATION_UNAVAILABLE'] };
    const second = { ...first, workflow_id: 'other', ready: true, offline_ready: true, reference_ready: true, readiness_reasons: [],
      draft: { sample_count: 2, updated_at: '2026-12-15' } };
    const view = { ...first, workflow_id: 'view', readiness_reasons: ['PACK_READ_ONLY'] };
    renderWithProviders(<PackCatalog data={{ ...data, workflows: [first, second, view] }} />);
    expect(screen.getByRole('status')).toHaveTextContent('1 of 3 ready');
    expect(screen.getByText(/Required reference data is unavailable/)).toHaveTextContent('Process isolation is unavailable');
    const blocked = screen.getAllByRole('article')[0];
    expect(blocked).toHaveTextContent('The workflow runtime is unavailable.');
    expect(blocked.textContent?.match(/Required reference data is unavailable/g)).toHaveLength(1);
    expect(screen.getByLabelText('Environment readiness')).toHaveTextContent('Environment for Count · v');
    await userEvent.click(screen.getByRole('switch', { name: 'Ready only' }));
    expect(screen.getByRole('status')).toHaveTextContent('1 of 1 ready');
    expect(screen.getByRole('article')).toHaveTextContent('2 records');
    expect(screen.getByRole('article')).toHaveTextContent('Start the run separately after preflight');
    expect(screen.queryByText(/pack install/)).toBeNull();
    expect(screen.getByRole('link', { name: 'Resume Draft' })).toHaveAttribute('href', '/workflows/other/new-run');
    expect(screen.getByLabelText('Environment readiness')).toHaveTextContent('Environment for Count · v');
  });
});
