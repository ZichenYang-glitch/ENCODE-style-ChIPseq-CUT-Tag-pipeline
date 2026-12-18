import { act, fireEvent, screen, waitFor } from '@testing-library/react';
import type { RJSFSchema } from '@rjsf/utils';
import userEvent from '@testing-library/user-event';
import { beforeEach, expect, it, vi } from 'vitest';
import { createIntakeScan, listIntakeScanRoots } from '../../../api/generated/intake/intake';
import type { IntakeScanResponse } from '../../../api/generated/models';
import { listCompatibleReferenceProfiles } from '../../../api/generated/workflows/workflows';
import type { SampleColumn } from '../../../contracts/schemaContract';
import { renderWithProviders } from '../../../test/test-utils';
import { PairingReconciliation } from './PairingReconciliation';

vi.mock('../../../api/generated/intake/intake');
vi.mock('../../../api/generated/workflows/workflows', () => ({
  listCompatibleReferenceProfiles: vi.fn(),
}));
const scan = vi.mocked(createIntakeScan);
const listRefs = vi.mocked(listCompatibleReferenceProfiles);
const draft = { draft_id: 'draft', base_revision: 2, contract_sha256: 'a'.repeat(64) };
const batch = 'project-a/batch-01';
const other = 'project-a/batch-02';
const apply = 'Apply Confirmed Pairs';

function response(id: string, ...folders: string[]): IntakeScanResponse {
  return {
    scan_id: id, next_cursor: null,
    files: folders.map(folder => ({
      file_ref: id + folder, display_path: folder + '/record.txt', size_bytes: 2, mtime: '2026-12-18T00:00:00Z',
    })),
    pairing_proposal: {
      ...draft, schema_version: 'pairing-proposal-v1', scan_id: id, proposal_id: id,
      proposal_digest: 'b'.repeat(64), created_at: '2026-12-18T00:00:00Z', expires_at: '2026-12-18T00:05:00Z',
      issues: [], entries: folders.map(folder => ({ operation: 'add', row_id: null, cells: { folder } })),
    },
  };
}

beforeEach(() => {
  vi.resetAllMocks();
  vi.mocked(listIntakeScanRoots).mockResolvedValue({ roots: [
    { root_id: 'in', display_name: 'Inputs' }, { root_id: 'alt', display_name: 'Archive' },
  ] });
});

async function mount() {
  const user = userEvent.setup();
  const onApply = vi.fn().mockResolvedValue(undefined);
  const onProposal = vi.fn();
  renderWithProviders(<PairingReconciliation workflowId="workflow" draftId={draft.draft_id}
    revision={draft.base_revision} contractSha256={draft.contract_sha256} onProposal={onProposal} onApply={onApply} />);
  const root = screen.getByLabelText('Controlled intake root');
  const input = screen.getByLabelText('Subfolder (optional)');
  await user.selectOptions(root, await screen.findByRole('option', { name: 'Inputs' }));
  return { user, root, input, submit: screen.getByText('Scan & Propose Pairs'), onApply, onProposal };
}

it('omits an empty prefix and retires the whole-root proposal before scanning a batch by keyboard', async () => {
  const current = response('scoped', batch);
  scan.mockResolvedValueOnce(response('all', batch, other)).mockResolvedValueOnce(current);
  const { user, input, submit, onApply, onProposal } = await mount();
  expect(screen.getByText(/Entire root/)).toBeVisible();
  await user.click(submit);
  await screen.findByText(other + '/record.txt');
  expect(scan.mock.calls[0][0]).toStrictEqual({ root_id: 'in', ...draft });
  expect(onProposal).toHaveBeenLastCalledWith(2);
  await user.type(input, batch);
  expect(screen.queryByText(apply)).toBeNull();
  expect(onProposal).toHaveBeenLastCalledWith(null);
  expect(screen.getByText(batch)).toBeVisible();
  await user.keyboard('{Enter}');
  await screen.findByText(batch + '/record.txt');
  expect(scan).toHaveBeenLastCalledWith({ root_id: 'in', prefix: batch, ...draft });
  expect(screen.queryByText(other + '/record.txt')).toBeNull();
  expect(onApply).not.toHaveBeenCalled();
  await user.click(screen.getByText(apply));
  expect(onApply).toHaveBeenCalledWith(current.pairing_proposal);
});

it('keeps the rejected path editable and never retries an invalid subfolder as the entire root', async () => {
  scan.mockRejectedValueOnce(new Error('missing')).mockResolvedValueOnce(response('fixed', batch));
  const { user, input, submit } = await mount();
  for (const value of ['   ', '/project', '../project', 'project//batch']) {
    fireEvent.change(input, { target: { value } });
    expect(input).toHaveAttribute('aria-invalid', 'true');
    expect(submit).toBeDisabled();
  }
  expect(scan).not.toHaveBeenCalled();
  await user.clear(input);
  await user.type(input, 'missing{Enter}');
  expect(await screen.findByRole('alert')).toHaveTextContent('Scan failed');
  expect(input).toHaveValue('missing');
  expect(scan).toHaveBeenCalledWith({ root_id: 'in', prefix: 'missing', ...draft });
  await user.clear(input);
  expect(screen.queryByRole('alert')).toBeNull();
  await user.type(input, batch + '{Enter}');
  await screen.findByText(apply);
  expect(scan).toHaveBeenCalledTimes(2);
});

it('ignores a late response after editing the scope and drops a visible proposal when switching roots', async () => {
  let resolve!: (value: IntakeScanResponse) => void;
  scan.mockReturnValueOnce(new Promise(done => { resolve = done; })).mockResolvedValueOnce(response('new', batch));
  const { user, root, input, submit, onProposal } = await mount();
  await user.click(submit);
  await screen.findByText('Scanning…');
  await user.type(input, batch + '{Enter}');
  await screen.findByText('new');
  onProposal.mockClear();
  await act(async () => resolve(response('old', other)));
  expect(onProposal).not.toHaveBeenCalled();
  expect(screen.getByText('new')).toBeVisible();
  await user.selectOptions(root, 'alt');
  expect(input).toHaveValue(batch);
  expect(screen.queryByText(apply)).toBeNull();
  expect(onProposal).toHaveBeenLastCalledWith(null);
});

it('discards an in-flight scan even if the user switches back to the same root without rescanning', async () => {
  let resolve!: (value: IntakeScanResponse) => void;
  scan.mockReturnValueOnce(new Promise(done => { resolve = done; }));
  const { user, root, submit, onProposal } = await mount();
  await user.click(submit);
  await screen.findByText('Scanning…');
  await user.selectOptions(root, 'alt');
  await user.selectOptions(root, 'in');
  await act(async () => resolve(response('old', other)));
  expect(onProposal).not.toHaveBeenCalledWith(2);
  expect(screen.queryByText(apply)).toBeNull();
  expect(submit).toBeEnabled();
});

const bulkCols: SampleColumn[] = [
  { key: 'sample_id', label: 'sample_id', description: null, required: true, kind: 'string', enumValues: null, defaultValue: '', readOnly: false },
  { key: 'fastq_1', label: 'fastq_1', description: null, required: true, kind: 'string', enumValues: null, defaultValue: '', readOnly: false },
  { key: 'fastq_2', label: 'fastq_2', description: null, required: false, kind: 'string', enumValues: null, defaultValue: '', readOnly: false },
  { key: 'strandedness', label: 'strandedness', description: null, required: true, kind: 'string', enumValues: ['forward', 'reverse', 'unstranded', 'auto'], defaultValue: '', readOnly: false },
  { key: 'library_id', label: 'library_id', description: null, required: true, kind: 'string', enumValues: null, defaultValue: '', readOnly: false },
  { key: 'lane_id', label: 'lane_id', description: null, required: true, kind: 'string', enumValues: null, defaultValue: '', readOnly: false },
  { key: 'layout', label: 'layout', description: null, required: true, kind: 'string', enumValues: ['SE', 'PE'], defaultValue: '', readOnly: false },
  { key: 'reference_id', label: 'reference_id', description: null, required: true, kind: 'string', enumValues: null, defaultValue: '', readOnly: false },
];

const bulkSchema: RJSFSchema = {
  type: 'array',
  items: {
    type: 'object',
    properties: {
      library_id: { type: 'string', pattern: '^[A-Za-z0-9][A-Za-z0-9_.-]{0,127}$' },
      lane_id: { type: 'string', pattern: '^[A-Za-z0-9][A-Za-z0-9_.-]{0,127}$' },
      reference_id: { type: 'string', pattern: '^[A-Za-z0-9][A-Za-z0-9_.-]{0,127}$' },
      strandedness: { type: 'string', enum: ['forward', 'reverse', 'unstranded', 'auto'] },
    },
  },
};

function bulkScanResponse(id: string): IntakeScanResponse {
  return {
    scan_id: id,
    next_cursor: null,
    files: [
      { file_ref: 'f1', display_path: 'S1_R1.fastq.gz', size_bytes: 100, mtime: '2026-12-18T00:00:00Z' },
      { file_ref: 'f2', display_path: 'S1_R2.fastq.gz', size_bytes: 100, mtime: '2026-12-18T00:00:00Z' },
    ],
    pairing_proposal: {
      ...draft,
      schema_version: 'pairing-proposal-v1',
      scan_id: id,
      proposal_id: id,
      proposal_digest: 'b'.repeat(64),
      created_at: '2026-12-18T00:00:00Z',
      expires_at: '2026-12-18T00:05:00Z',
      issues: [],
      entries: [{ operation: 'add', row_id: null, cells: { sample_id: 'S1', fastq_1: 'f1', fastq_2: 'f2', layout: 'PE' } }],
    },
  };
}

it('previews, allows editing/skipping, validates, and passes completions without altering the sealed proposal', async () => {
  const user = userEvent.setup();
  const onApply = vi.fn().mockResolvedValue(undefined);
  const scanRes = bulkScanResponse('bulk-1');
  const snapshotBefore = structuredClone(scanRes.pairing_proposal);
  scan.mockResolvedValueOnce(scanRes);
  listRefs.mockResolvedValueOnce({
    profiles: [{ reference_profile_revision_id: 'GRCh38-v1', name: 'Human GRCh38', ready: true }],
    next_cursor: null,
    complete: true,
  });

  renderWithProviders(
    <PairingReconciliation
      workflowId="bulk"
      draftId={draft.draft_id}
      revision={draft.base_revision}
      contractSha256={draft.contract_sha256}
      sampleColumns={bulkCols}
      sampleSchema={bulkSchema}
      existingRows={[]}
      onProposal={vi.fn()}
      onApply={onApply}
    />,
  );
  await user.selectOptions(screen.getByLabelText('Controlled intake root'), await screen.findByRole('option', { name: 'Inputs' }));
  await user.click(screen.getByRole('button', { name: 'Scan & Propose Pairs' }));
  await screen.findByRole('heading', { name: /Suggested draft completions/ });

  const libInput = screen.getByLabelText(/^library_id/);
  const laneInput = screen.getByLabelText(/^lane_id/);
  const refInput = screen.getByLabelText(/^reference_id/);
  const strandSelect = screen.getByLabelText(/^strandedness/);
  await waitFor(() => expect(refInput).toHaveValue('GRCh38-v1'));
  expect(libInput).toHaveValue('local-lib-1');
  expect(laneInput).toHaveValue('local-lane-1');
  expect(strandSelect).toHaveValue('auto');

  // Invalid format blocks apply and keeps regex inside Technical details.
  await user.clear(libInput);
  await user.type(libInput, 'bad lib');
  expect(screen.getByRole('button', { name: apply })).toBeDisabled();
  expect(screen.getByText('library_id has an unsupported format.')).toBeVisible();
  expect(screen.getByText('Technical details')).toBeVisible();

  await user.clear(libInput);
  await user.type(libInput, 'lib-custom');
  await user.selectOptions(strandSelect, 'reverse');
  await user.click(screen.getByLabelText('Include lane_id'));
  expect(laneInput).toBeDisabled();
  expect(screen.getByRole('button', { name: apply })).toBeEnabled();

  await user.click(screen.getByRole('button', { name: apply }));
  expect(onApply).toHaveBeenCalledWith(snapshotBefore, {
    strandedness: 'reverse',
    library_id: 'lib-custom',
    reference_id: 'GRCh38-v1',
  });
  expect(scanRes.pairing_proposal).toEqual(snapshotBefore);
});

it('can skip all and restore suggestions, and stays neutral when references are missing or multiple', async () => {
  const user = userEvent.setup();
  const onApply = vi.fn().mockResolvedValue(undefined);
  scan.mockResolvedValueOnce(bulkScanResponse('bulk-2'));
  listRefs.mockResolvedValueOnce({
    profiles: [
      { reference_profile_revision_id: 'ref-a', name: 'Ref A', ready: true },
      { reference_profile_revision_id: 'ref-b', name: 'Ref B', ready: true },
    ],
    next_cursor: null,
    complete: true,
  });

  renderWithProviders(
    <PairingReconciliation
      workflowId="bulk"
      draftId={draft.draft_id}
      revision={draft.base_revision}
      contractSha256={draft.contract_sha256}
      sampleColumns={bulkCols}
      sampleSchema={bulkSchema}
      existingRows={[]}
      onProposal={vi.fn()}
      onApply={onApply}
    />,
  );
  await user.selectOptions(screen.getByLabelText('Controlled intake root'), await screen.findByRole('option', { name: 'Inputs' }));
  await user.click(screen.getByRole('button', { name: 'Scan & Propose Pairs' }));
  await screen.findByText(/2 compatible ready references are available/);

  const refSelect = screen.getByLabelText(/^reference_id/);
  expect(refSelect).toHaveValue('');
  await user.click(screen.getByRole('button', { name: 'Skip all suggestions' }));
  expect(screen.getByLabelText(/^library_id/)).toBeDisabled();
  await user.click(screen.getByRole('button', { name: apply }));
  expect(onApply).toHaveBeenCalledWith(expect.objectContaining({ proposal_id: 'bulk-2' }));
  expect(onApply.mock.calls[0]).toHaveLength(1);
});

it('keeps Skip all suggestions active when the compatible reference reply arrives later, unless restored', async () => {
  const user = userEvent.setup();
  const onApply = vi.fn().mockResolvedValue(undefined);
  scan.mockResolvedValueOnce(bulkScanResponse('bulk-late-ref'));
  let resolveRefs!: (value: {
    profiles: Array<{ reference_profile_revision_id: string; name: string; ready: boolean }>;
    next_cursor: string | null;
    complete: boolean;
  }) => void;
  listRefs.mockImplementationOnce(() => new Promise((resolve) => { resolveRefs = resolve; }));

  renderWithProviders(
    <PairingReconciliation
      workflowId="bulk"
      draftId={draft.draft_id}
      revision={draft.base_revision}
      contractSha256={draft.contract_sha256}
      sampleColumns={bulkCols}
      sampleSchema={bulkSchema}
      existingRows={[]}
      onProposal={vi.fn()}
      onApply={onApply}
    />,
  );
  await user.selectOptions(screen.getByLabelText('Controlled intake root'), await screen.findByRole('option', { name: 'Inputs' }));
  await user.click(screen.getByRole('button', { name: 'Scan & Propose Pairs' }));
  await screen.findByText('Checking…');

  await user.click(screen.getByRole('button', { name: 'Skip all suggestions' }));

  await act(async () => {
    resolveRefs({
      profiles: [{ reference_profile_revision_id: 'ref2', name: 'Synthetic Ref2', ready: true }],
      next_cursor: null,
      complete: true,
    });
  });

  await screen.findByText(/Only compatible ready reference on this site: Synthetic Ref2/);
  const refInput = screen.getByLabelText(/^reference_id/);
  expect(refInput).toHaveValue('');
  expect(refInput).toBeDisabled();
  expect(screen.getByLabelText('Include reference_id')).not.toBeChecked();

  await user.click(screen.getByRole('button', { name: apply }));
  expect(onApply).toHaveBeenCalledTimes(1);
  expect(onApply.mock.calls[0]).toHaveLength(1);

  await user.click(screen.getByRole('button', { name: 'Restore suggestions' }));
  expect(refInput).toBeEnabled();
  expect(refInput).toHaveValue('ref2');
});

it('queries site references even when schema defines reference_id.default and never uses an unlisted default', async () => {
  const user = userEvent.setup();
  const onApply = vi.fn().mockResolvedValue(undefined);
  scan.mockResolvedValueOnce(bulkScanResponse('bulk-default-ref'));
  listRefs.mockResolvedValueOnce({
    profiles: [{ reference_profile_revision_id: 'ref2', name: 'Synthetic Ref2', ready: true }],
    next_cursor: null,
    complete: true,
  });

  const defaultedCols = bulkCols.map((col) =>
    col.key === 'reference_id' ? { ...col, defaultValue: 'unlisted-v7' } : col,
  );
  const defaultedSchema: RJSFSchema = {
    type: 'array',
    items: {
      type: 'object',
      properties: {
        ...(bulkSchema.items as { properties: Record<string, unknown> }).properties,
        reference_id: { type: 'string', pattern: '^[A-Za-z0-9][A-Za-z0-9_.-]{0,127}$', default: 'unlisted-v7' },
      },
    },
  };

  renderWithProviders(
    <PairingReconciliation
      workflowId="bulk"
      draftId={draft.draft_id}
      revision={draft.base_revision}
      contractSha256={draft.contract_sha256}
      sampleColumns={defaultedCols}
      sampleSchema={defaultedSchema}
      existingRows={[]}
      onProposal={vi.fn()}
      onApply={onApply}
    />,
  );
  await user.selectOptions(screen.getByLabelText('Controlled intake root'), await screen.findByRole('option', { name: 'Inputs' }));
  await user.click(screen.getByRole('button', { name: 'Scan & Propose Pairs' }));
  const refInput = await screen.findByLabelText(/^reference_id/);
  await waitFor(() => expect(refInput).toHaveValue('ref2'));
  expect(listRefs).toHaveBeenCalledTimes(1);
  expect(screen.queryByDisplayValue('unlisted-v7')).toBeNull();
});

it('preserves manually selected reference across Skip all suggestions and Restore suggestions when multiple references exist', async () => {
  const user = userEvent.setup();
  const onApply = vi.fn().mockResolvedValue(undefined);
  scan.mockResolvedValueOnce(bulkScanResponse('bulk-multi-manual-ref'));
  listRefs.mockResolvedValueOnce({
    profiles: [
      { reference_profile_revision_id: 'ref2', name: 'Synthetic Ref2', ready: true },
      { reference_profile_revision_id: 'ref3', name: 'Synthetic Ref3', ready: true },
    ],
    next_cursor: null,
    complete: true,
  });

  renderWithProviders(
    <PairingReconciliation
      workflowId="bulk"
      draftId={draft.draft_id}
      revision={draft.base_revision}
      contractSha256={draft.contract_sha256}
      sampleColumns={bulkCols}
      sampleSchema={bulkSchema}
      existingRows={[]}
      onProposal={vi.fn()}
      onApply={onApply}
    />,
  );
  await user.selectOptions(screen.getByLabelText('Controlled intake root'), await screen.findByRole('option', { name: 'Inputs' }));
  await user.click(screen.getByRole('button', { name: 'Scan & Propose Pairs' }));
  await screen.findByText(/2 compatible ready references are available/);

  const refSelect = screen.getByLabelText(/^reference_id/);
  await user.selectOptions(refSelect, 'ref3');
  expect(refSelect).toHaveValue('ref3');

  // Skip one suggested field, then Restore suggestions: manual ref3 must remain selected.
  await user.click(screen.getByLabelText('Include lane_id'));
  expect(screen.getByLabelText(/^lane_id/)).toBeDisabled();
  await user.click(screen.getByRole('button', { name: 'Restore suggestions' }));
  expect(screen.getByLabelText(/^lane_id/)).toHaveValue('local-lane-1');
  expect(refSelect).toHaveValue('ref3');

  // Skip all suggestions: suggested fields become skipped while manual ref3 stays selected and enabled.
  await user.click(screen.getByRole('button', { name: 'Skip all suggestions' }));
  expect(screen.getByLabelText(/^lane_id/)).toBeDisabled();
  expect(screen.getByLabelText(/^library_id/)).toBeDisabled();
  expect(screen.getByLabelText(/^strandedness/)).toBeDisabled();
  expect(refSelect).toBeEnabled();
  expect(refSelect).toHaveValue('ref3');

  await user.click(screen.getByRole('button', { name: apply }));
  expect(onApply).toHaveBeenCalledWith(expect.objectContaining({ proposal_id: 'bulk-multi-manual-ref' }), {
    reference_id: 'ref3',
  });
});
