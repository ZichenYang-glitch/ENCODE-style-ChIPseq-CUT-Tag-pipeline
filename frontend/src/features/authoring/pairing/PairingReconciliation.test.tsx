import { act, fireEvent, screen, waitFor } from '@testing-library/react';
import type { RJSFSchema } from '@rjsf/utils';
import userEvent from '@testing-library/user-event';
import { beforeEach, expect, it, vi } from 'vitest';
import { createIntakeScan, listIntakeScanRoots } from '../../../api/generated/intake/intake';
import type { IntakeScanResponse } from '../../../api/generated/models';
import { listCompatibleReferenceProfiles } from '../../../api/generated/workflows/workflows';
import type { SampleColumn } from '../../../contracts/schemaContract';
import { renderWithProviders } from '../../../test/test-utils';
import { scanProposal } from './scanProposal';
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

const reads = ['fastq_1', 'fastq_2'];

async function mount(pathColumns: string[] = [], columns = bulkCols) {
  const user = userEvent.setup();
  const onApply = vi.fn().mockResolvedValue(undefined);
  const onProposal = vi.fn();
  renderWithProviders(<PairingReconciliation pathColumns={pathColumns} sampleColumns={columns.filter(col => pathColumns.includes(col.key))}
    workflowId="workflow" draftId={draft.draft_id}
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
  expect(scan.mock.calls[0][0]).toStrictEqual({ view: 'groups', root_id: 'in', ...draft });
  expect(onProposal).toHaveBeenLastCalledWith(2);
  await user.type(input, batch);
  expect(screen.queryByText(apply)).toBeNull();
  expect(onProposal).toHaveBeenLastCalledWith(null);
  expect(screen.getByText(batch)).toBeVisible();
  await user.keyboard('{Enter}');
  await screen.findByText(batch + '/record.txt');
  expect(scan).toHaveBeenLastCalledWith({ view: 'groups', root_id: 'in', prefix: batch, ...draft });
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
  expect(scan).toHaveBeenCalledWith({ view: 'groups', root_id: 'in', prefix: 'missing', ...draft });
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

function groupPage(start: number, count: number, next_cursor: string | null, total_entries = 51): IntakeScanResponse {
  const base = bulkScanResponse('groups');
  const ids = Array.from({ length: count }, (_, i) => 'S' + (i + start));
  return {
    scan_id: base.scan_id, next_cursor, total_entries, total_issues: 0, pairing_proposal: null,
    files: ids.flatMap(id => base.files.map((file, i) => ({
      ...file, file_ref: id + '-' + i, display_path: batch + '/' + id + '_R' + (i + 1) + '.fq',
    }))),
    pairing_page: {
      ...base.pairing_proposal!,
      entries: ids.map(id => ({
        operation: 'add', row_id: null, cells: { sample_id: id, fastq_1: id + '-0', fastq_2: id + '-1' },
      })),
    },
  };
}

it('reviews all 51 pairs together, flags only a cross-folder pair and submits the original references', async () => {
  const first = groupPage(1, 50, 'more');
  const last = groupPage(51, 1, null);
  last.files[1].display_path = other + '/S51_R2.fq';
  scan.mockResolvedValueOnce(first).mockResolvedValueOnce(last);
  const { user, submit, onApply } = await mount(reads);
  await user.click(submit);
  const confirm = await screen.findByText(apply);
  expect(scan).toHaveBeenLastCalledWith({ view: 'groups', root_id: 'in', ...draft, cursor: 'more' });
  expect(screen.getAllByText(/fastq_1=/)).toHaveLength(51);
  expect(screen.getByText(/belong together across folders/)).toBeVisible();
  const pair = screen.getByText('Different folders').closest('li');
  expect(pair).toBe(screen.getAllByRole('listitem')[0]);
  expect(pair).toHaveTextContent('fastq_1=' + batch + '/S51_R1.fq');
  expect(pair).toHaveTextContent('fastq_2=' + other + '/S51_R2.fq');
  expect(screen.getAllByText(/S51_R2.fq/)).toHaveLength(1);
  expect(screen.queryByText(/S51-1/)).toBeNull();
  await user.click(confirm);
  expect(onApply).toHaveBeenCalledWith({
    ...first.pairing_page, entries: [...first.pairing_page!.entries, ...last.pairing_page!.entries],
  });
});

it('assembles all 2,000 generic files in order from group pages', async () => {
  const base = bulkScanResponse('files');
  const ids = Array.from({ length: 2000 }, (_, i) => String(i));
  for (let start = 0; start < ids.length; start += 100) {
    const batchIds = ids.slice(start, start + 100);
    scan.mockResolvedValueOnce({
      scan_id: base.scan_id, next_cursor: ids[start + 100] ?? null,
      total_entries: ids.length, total_issues: 0, pairing_proposal: null,
      files: batchIds.map(id => ({ ...base.files[0], file_ref: id, display_path: id + '.tsv' })),
      pairing_page: {
        ...base.pairing_proposal!,
        entries: batchIds.map(id => ({ operation: 'add', row_id: null, cells: { input_file: id } })),
      },
    });
  }
  const { proposal, byRef } = await scanProposal({ view: 'groups', root_id: 'in', ...draft }, ['input_file']);
  expect(proposal?.entries.map(entry => byRef.get(entry.cells.input_file)?.display_path)).toEqual(ids.map(id => id + '.tsv'));
  expect(scan).toHaveBeenCalledTimes(20);
});

it('joins both ends of a legacy pair split across directory pages', async () => {
  const full = bulkScanResponse('legacy');
  scan.mockResolvedValueOnce({ ...full, next_cursor: 'more', files: full.files.slice(0, 1) })
    .mockResolvedValueOnce({ ...full, files: full.files.slice(1) });
  const { user, submit, onApply } = await mount(reads);
  await user.click(submit);
  await user.click(await screen.findByText(apply));
  expect(screen.getByText('fastq_1=S1_R1.fastq.gz').closest('li')).toHaveTextContent('fastq_2=S1_R2.fastq.gz');
  expect(onApply).toHaveBeenCalledWith(full.pairing_proposal);
});

it('collects issue-only pages and blocks confirmation on a late error', async () => {
  const pages = [groupPage(1, 1, 'issues', 1), groupPage(2, 0, null, 1)];
  for (const page of pages) page.total_issues = 2;
  pages[0].pairing_page!.issues.push({ severity: 'warning', code: 'FIRST', message: 'Check sample' });
  pages[1].pairing_page!.issues.push({ severity: 'error', code: 'LAST', message: 'Ambiguous file' });
  scan.mockResolvedValueOnce(pages[0]).mockResolvedValueOnce(pages[1]);
  const { user, submit } = await mount(reads);
  await user.click(submit);
  expect(await screen.findByText(apply)).toBeDisabled();
  expect(screen.getByText('FIRST')).toBeVisible();
  expect(screen.getByText('LAST')).toBeVisible();
});

it('keeps late errors first and exposes all warning paths without enabling confirmation', async () => {
  const result = response('many-issues');
  const issues = result.pairing_proposal!.issues;
  for (let i = 0; i < 100; i++) {
    issues.push({ severity: 'warning', code: 'CHECK', message: 'Check file', path: i + '.tsv' });
  }
  issues.push({ severity: 'error', code: 'LAST', message: 'Conflict', path: 'conflict.tsv' });
  scan.mockResolvedValueOnce(result);
  const { user, submit } = await mount();
  await user.click(submit);
  const pages = await screen.findByRole('combobox', { name: 'Scan issues page' });
  expect(screen.getAllByRole('listitem')).toHaveLength(100);
  expect(screen.getAllByRole('listitem')[0]).toHaveTextContent('conflict.tsv');
  await user.selectOptions(pages, '1');
  expect(screen.getByText('99.tsv')).toBeVisible();
  expect(screen.getByText(apply)).toBeDisabled();
});

it('does not treat an empty required mate as optional', async () => {
  const result = bulkScanResponse('missing');
  result.pairing_proposal!.entries[0].cells.fastq_2 = '';
  scan.mockResolvedValueOnce(result);
  const { user, submit } = await mount(reads);
  await user.click(submit);
  expect(await screen.findByText(apply)).toBeDisabled();
});

it('shows both conflicting paths even when the grouped scan has no applicable files', async () => {
  const result = response('conflict');
  result.pairing_proposal!.issues.push({
    severity: 'error', code: 'AMBIGUOUS_SAMPLE_FILE', message: 'AMBIGUOUS_SAMPLE_FILE',
    path: 'second/same.tsv', hint: 'first/same.tsv',
  });
  scan.mockResolvedValueOnce(result);
  const { user, submit } = await mount();
  await user.click(submit);
  expect(await screen.findByText(apply)).toBeDisabled();
  expect(screen.getByText('first/same.tsv')).toBeVisible();
  expect(screen.getByText('second/same.tsv')).toBeVisible();
  expect(screen.queryByText(/Scanned files/)).toBeNull();
});

it.each(['empty', 'omitted'])('blocks a schema-required second file when %s without a layout column', async fault => {
  const first = groupPage(1, 1, 'next', 2);
  const last = groupPage(2, 1, null, 2);
  const cells = last.pairing_page!.entries[0].cells;
  if (fault === 'empty') cells.fastq_2 = '';
  else delete cells.fastq_2;
  last.files.pop();
  scan.mockResolvedValueOnce(first).mockResolvedValueOnce(last);
  const required = bulkCols.filter(col => reads.includes(col.key)).map(col => ({ ...col, isPath: true, required: true }));
  const { user, submit, onApply } = await mount(reads, required);
  await user.click(submit);
  const confirm = await screen.findByText(apply);
  expect(confirm).toBeDisabled();
  await user.click(confirm);
  expect(onApply).not.toHaveBeenCalled();
});

it('resolves a legacy single end beyond 100 unrelated files without requesting an empty mate', async () => {
  const last = bulkScanResponse('legacy');
  last.pairing_proposal!.entries[0].cells = { sample_id: 'S1', fastq_1: 'f1', fastq_2: '' };
  last.files.pop();
  scan.mockResolvedValueOnce({
    ...last, next_cursor: 'legacy.100',
    files: Array.from({ length: 100 }, (_, i) => ({ ...last.files[0], file_ref: 'other-' + i, display_path: i + '.txt' })),
  }).mockResolvedValueOnce(last);
  const { user, submit } = await mount(reads);
  await user.click(submit);
  expect((await screen.findByText('fastq_1=S1_R1.fastq.gz')).closest('li')).toHaveTextContent('sample_id=S1');
  expect(screen.queryByText(/fastq_2=/)).toBeNull();
  expect(screen.getByText(apply)).toBeEnabled();
  expect(screen.queryByText(/\.txt|Different folders/)).toBeNull();
  expect(scan).toHaveBeenCalledTimes(2);
});

it.each([
  'early end', 'cursor loop', 'scan', 'proposal', 'digest', 'revision', 'contract', 'draft',
  'changed totals', 'missing issues', 'missing mate', 'empty path', 'replayed group', 'mixed formats',
])('never offers partial confirmation on %s', async fault => {
  const first = groupPage(1, 1, 'next', 2);
  const last = groupPage(2, 1, null, 2);
  const part = last.pairing_page!;
  switch (fault) {
    case 'early end': first.next_cursor = null; break;
    case 'cursor loop': first.total_entries = last.total_entries = 3; last.next_cursor = 'next'; break;
    case 'scan': last.scan_id = part.scan_id = 'other'; break;
    case 'proposal': part.proposal_id = 'other'; break;
    case 'digest': part.proposal_digest = 'd'.repeat(64); break;
    case 'revision': part.base_revision++; break;
    case 'contract': part.contract_sha256 = 'e'.repeat(64); break;
    case 'draft': part.draft_id = 'other'; break;
    case 'changed totals': first.total_entries = 3; break;
    case 'missing issues': first.total_issues = last.total_issues = 1; break;
    case 'missing mate': last.files.pop(); break;
    case 'empty path': last.files[1].display_path = ''; break;
    case 'replayed group': last.pairing_page = first.pairing_page; last.files = first.files; break;
    case 'mixed formats': last.pairing_proposal = part; delete last.pairing_page; break;
  }
  scan.mockResolvedValueOnce(first).mockResolvedValueOnce(last);
  const { user, submit, onProposal } = await mount(reads);
  await user.click(submit);
  expect(await screen.findByRole('alert')).toHaveTextContent('Scan failed');
  expect(screen.queryByText(apply)).toBeNull();
  expect(onProposal).not.toHaveBeenCalledWith(draft.base_revision);
  expect(scan).toHaveBeenCalledTimes(fault === 'early end' ? 1 : 2);
});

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
      pathColumns={reads}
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
      pathColumns={reads}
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
      pathColumns={reads}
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
      pathColumns={reads}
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
      pathColumns={reads}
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
