import { screen } from '@testing-library/react';
import userEvent from '@testing-library/user-event';
import { Route, Routes } from 'react-router-dom';
import { beforeEach, expect, it, vi } from 'vitest';
import { renderWithProviders } from '../../test/test-utils';
import { PackDetailPage } from './detail';

const api = vi.hoisted(() => ({ getWorkflow: vi.fn(), getWorkflowSchema: vi.fn() }));
vi.mock('../../api/generated/workflows/workflows', () => api);

function openPack() {
  return renderWithProviders(<Routes><Route path="/workflows/:workflowId" element={<PackDetailPage />} /></Routes>,
    { route: '/workflows/second' });
}

beforeEach(() => {
  vi.clearAllMocks();
  api.getWorkflow.mockResolvedValue({
    environment: { container_ready: 0, container_total: 0, reference_ready: false, issues: [] },
    workflow: { workflow_id: 'second', name: 'Second Pack', version: '1.1', contract_sha256: 'a'.repeat(64), ready: false, hooks: [], tier: 1 },
  });
});

it('reads a blocked Pack’s input fields only on request, without opening a draft', async () => {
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
});

it('asks for a refresh when a newly fetched schema belongs to a different form', async () => {
  api.getWorkflowSchema.mockResolvedValue({ contract_sha256: 'b'.repeat(64), config_schema: { properties: { changed: {} } } });
  openPack();
  await userEvent.click(await screen.findByText('Parameters and sample columns'));
  expect(await screen.findByText(/Pack inputs changed/)).toBeVisible();
  expect(screen.queryByText('changed')).toBeNull();
});
