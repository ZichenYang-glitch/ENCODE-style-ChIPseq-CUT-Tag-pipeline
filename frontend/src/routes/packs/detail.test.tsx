import { screen, within } from '@testing-library/react';
import userEvent from '@testing-library/user-event';
import { Link, Route, Routes } from 'react-router-dom';
import { beforeEach, expect, it, vi } from 'vitest';
import { renderWithProviders } from '../../test/test-utils';
import { PackDetailPage } from './detail';

const api = vi.hoisted(() => ({ getWorkflow: vi.fn(), getWorkflowSchema: vi.fn() }));
vi.mock('../../api/generated/workflows/workflows', () => api);

function openPack() {
  return renderWithProviders(<>
    <Link to="/workflows/next">Switch workflow</Link>
    <Routes><Route path="/workflows/:workflowId" element={<PackDetailPage />} /></Routes>
  </>, { route: '/workflows/second' });
}

const workflow = { workflow_id: 'second', name: 'Second Pack', version: '1.1', contract_sha256: 'a'.repeat(64), ready: false, hooks: [], tier: 1 };
const environment = { container_ready: 0, container_total: 0, reference_ready: false, issues: [] };

beforeEach(() => {
  vi.clearAllMocks();
  api.getWorkflow.mockResolvedValue({ workflow, environment });
});

it('reads a blocked Pack’s input fields only on request, without opening a draft', async () => {
  api.getWorkflow.mockResolvedValueOnce({
    workflow: { ...workflow, readiness_reasons: ['REFERENCE_UNAVAILABLE'] },
    environment: { ...environment, issues: [{ code: 'REFERENCE_UNAVAILABLE', message: 'REFERENCE_UNAVAILABLE', severity: 'error' }] },
  });
  api.getWorkflowSchema.mockResolvedValue({
    contract_sha256: 'a'.repeat(64),
    config_schema: { properties: { threshold: {}, scale: {} }, required: ['scale'],
      'x-helixweave-parameters': [
        { name: 'threshold', group: 'limits', status: 'editable', hidden: true },
        { name: 'fixed', group: 'limits', status: 'fixed' },
      ] },
    sample_schema: { items: { properties: { sample: {} }, required: ['sample'] } },
  });
  openPack();
  const toggle = await screen.findByText('Parameters and sample columns');
  expect(api.getWorkflowSchema).not.toHaveBeenCalled();
  await userEvent.click(toggle);
  expect(await screen.findByText('scale · required')).toBeVisible();
  expect(screen.getByText('threshold · advanced')).toBeVisible();
  expect(screen.queryByText('fixed')).toBeNull();
  expect(screen.getByText('sample · required')).toBeVisible();
  expect(api.getWorkflowSchema).toHaveBeenCalledWith('second', expect.anything());
  expect(screen.getByRole('button', { name: 'New Run' })).toBeDisabled();
  expect(screen.getByRole('alert')).toHaveTextContent('Required reference data is unavailable. Contact your site administrator.');
  expect(screen.getByRole('alert')).not.toHaveTextContent('REFERENCE_UNAVAILABLE');
  await userEvent.click(screen.getByText(/Environment for/));
  expect(screen.getByText('REFERENCE_UNAVAILABLE')).toBeVisible();
});

it('searches the local upstream catalog in a preview and drops it when switching workflows', async () => {
  const user = userEvent.setup();
  api.getWorkflow.mockResolvedValueOnce({
    workflow: { ...workflow, readiness_reasons: ['PACK_READ_ONLY'], offline_ready: false, reference_ready: false },
    environment,
  }).mockResolvedValueOnce({ workflow: { ...workflow, workflow_id: 'next', version: '2', ready: true, draft: { sample_count: 1 } }, environment });
  api.getWorkflowSchema.mockResolvedValueOnce({
    contract_sha256: workflow.contract_sha256,
    config_schema: { properties: { scale: { title: 'Magnitude' } }, 'x-helixweave-parameters': [
      { name: 'scale', group: 'Limits', status: 'editable' },
      { name: 'mode', group: 'Limits', status: 'fixed', hidden: true },
      { name: 'index', group: 'Files', status: 'reference' },
      { name: 'target', group: 'Files', status: 'managed' },
      { name: 'missing', group: 'Files', status: 'editable' },
    ] },
    sample_schema: { items: { properties: { sample: {} }, required: ['sample'] } },
  }).mockResolvedValueOnce({
    contract_sha256: workflow.contract_sha256,
    config_schema: { properties: { size: {}, step: {} }, 'x-helixweave-parameters': [
      { name: 'step', group: 'Output', status: 'editable' },
    ] },
    sample_schema: { items: { properties: { row: {} } } },
  });
  openPack();
  expect(await screen.findByText(/preview only/)).toHaveTextContent('drafts and runs are disabled');
  expect(screen.getByRole('link', { name: 'Choose another workflow' })).toHaveAttribute('href', '/workflows');
  expect(screen.queryByRole('alert')).toBeNull();
  expect(screen.queryByText(/New Run|Resume Draft|Missing|unavailable|PACK_READ_ONLY|Environment for/)).toBeNull();
  await user.click(screen.getByText('Parameters and sample columns'));
  const search = await screen.findByRole('searchbox', { name: 'Parameter search' });
  expect(screen.getByText('scale · optional')).toBeVisible();
  expect(screen.getByText('Supplied by the reference profile').parentElement).toHaveTextContent('index');
  await user.type(search, ' --MODE ');
  const matches = within(screen.getByRole('list', { name: 'Matching upstream parameters' }));
  expect(matches.getByRole('listitem')).toHaveTextContent(/--mode.*Hidden upstream.*Fixed by this Pack/);
  await user.clear(search);
  await user.type(search, 'Files');
  expect(screen.getByText('3 of 5 upstream parameters')).toBeVisible();
  expect(screen.getByText('--index').closest('li')).toHaveTextContent('Supplied by the reference profile');
  expect(screen.getByText('--target').closest('li')).toHaveTextContent('Managed by the site');
  expect(screen.getByText('--missing').closest('li')).toHaveTextContent('Not exposed by this Pack');
  await user.clear(search);
  await user.type(search, 'magnitude');
  expect(screen.getByText('--scale').closest('li')).toHaveTextContent('Optional parameter');
  await user.type(search, 'x');
  expect(screen.getByText('No parameters match your search.')).toBeVisible();
  expect(api.getWorkflowSchema).toHaveBeenCalledTimes(1);
  await user.click(screen.getByText('Switch workflow'));
  expect(await screen.findByRole('link', { name: 'Resume Draft' })).toHaveAttribute('href', '/workflows/next/new-run');
  expect(screen.queryByText(/preview only|No parameters match|Choose another workflow/)).toBeNull();
  expect(api.getWorkflowSchema).toHaveBeenCalledTimes(1);
  await user.click(screen.getByText('Parameters and sample columns'));
  expect(await screen.findByText('size · optional')).toBeVisible();
  expect(screen.getByRole('searchbox')).toHaveValue('');
  expect(screen.queryByText(/mode|scale|index/)).toBeNull();
});

it('keeps the preview exit on a failed read and falls back to declared fields without a valid catalog', async () => {
  api.getWorkflow.mockResolvedValueOnce({ workflow: { ...workflow, readiness_reasons: ['PACK_READ_ONLY'] }, environment });
  api.getWorkflowSchema.mockRejectedValueOnce(new Error('private diagnostic')).mockResolvedValueOnce({
    contract_sha256: workflow.contract_sha256,
    config_schema: { properties: { step: {} }, 'x-helixweave-parameters': [{ name: 'invalid' }] },
    sample_schema: { items: { properties: { sample: {} } } },
  });
  openPack();
  const toggle = await screen.findByText('Parameters and sample columns');
  await userEvent.click(toggle);
  expect(await screen.findByRole('alert')).toHaveTextContent('Could not load Pack inputs.');
  expect(screen.getByRole('link', { name: 'Choose another workflow' })).toBeVisible();
  await userEvent.click(toggle);
  await userEvent.click(toggle);
  expect(await screen.findByText('step')).toBeVisible();
  expect(screen.queryByText(/private diagnostic|invalid|New Run/)).toBeNull();
  expect(screen.queryByRole('searchbox')).toBeNull();
  expect(api.getWorkflowSchema).toHaveBeenCalledTimes(2);
});

it('asks for a refresh when a newly fetched schema belongs to a different form', async () => {
  api.getWorkflowSchema.mockResolvedValue({ contract_sha256: 'b'.repeat(64), config_schema: { properties: { changed: {} } } });
  openPack();
  await userEvent.click(await screen.findByText('Parameters and sample columns'));
  expect(await screen.findByText(/Pack inputs changed/)).toBeVisible();
  expect(screen.queryByText('changed')).toBeNull();
});
