import { act, fireEvent, render, screen } from '@testing-library/react';
import userEvent from '@testing-library/user-event';
import { afterEach, expect, it, vi } from 'vitest';
import { PLATFORM_AUTHORING_LIMITS } from '../../contracts/schemaContract';
import { buildPatchReview, emptyIntakeState, validateIntakePatch, type IntakePatchV1 } from '../authoring/model/intakePatch';
import ImportProposal from './ImportProposal';

const proposal: IntakePatchV1 = {
  schema_version: 'intake-patch-v1', proposal_id: 'example', agent_id: 'external',
  draft_id: 'draft', base_revision: 2, contract_sha256: 'abc',
  commands: [{ type: 'set_config', path: ['count'], value: 0 }],
};
const context = { draft_id: 'draft', revision: 2, contract_sha256: 'abc', rows: [], columns: [], allow_patch: true };
const previewPatch = vi.fn((input: unknown) => {
  const checked = validateIntakePatch(input, context);
  if (!checked.ok) return checked;
  return { ...checked, diff: buildPatchReview(checked.value.commands, emptyIntakeState({ count: 7 })) };
});
const applyPatch = vi.fn().mockResolvedValue(undefined);
vi.mock('../../app/agent-context', () => ({
  useAgentContext: () => ({ grant: { ...context, kind: 'draft', previewPatch, applyPatch } }),
}));

afterEach(() => {
  vi.restoreAllMocks();
  vi.clearAllMocks();
});

function openImport() {
  const close = vi.fn();
  const { unmount } = render(<ImportProposal close={close} />);
  const picker = screen.getByLabelText('Choose proposal file');
  const editor = screen.getByRole('textbox', { name: 'Proposal JSON' });
  const preview = screen.getByRole('button', { name: 'Preview changes' });
  const edit = (value: string) => fireEvent.change(editor, { target: { value } });
  return { picker, editor, preview, edit, close, unmount };
}

const jsonFile = (source: BlobPart) => new File([source], 'proposal.json', { type: 'application/json' });
const apply = () => screen.getByRole('button', { name: 'Apply all to draft' });

async function backToEdit(source: string) {
  await userEvent.click(screen.getByRole('button', { name: 'Back to edit' }));
  const editor = screen.getByRole('textbox', { name: 'Proposal JSON' });
  expect(editor).toHaveFocus();
  expect(editor).toHaveValue(source);
  expect(screen.queryByRole('button', { name: 'Apply all to draft' })).toBeNull();
  return editor;
}

it('keeps the full file text between reviews and applies only the revised commands', async () => {
  const fetch = vi.spyOn(globalThis, 'fetch');
  const { picker, editor, preview, close } = openImport();
  const source = JSON.stringify({ requires_human_approval: true, proposal, preview: 'forged' });
  await userEvent.upload(picker, jsonFile(source));
  expect(await screen.findByDisplayValue(source)).toBe(editor);
  expect(picker).toHaveValue('');
  expect(fetch).not.toHaveBeenCalled();
  expect(previewPatch).not.toHaveBeenCalled();
  await userEvent.click(preview);
  expect(previewPatch).toHaveBeenCalledWith(proposal);
  const card = screen.getByRole('article', { name: 'Draft Patch Card' });
  expect(card).toHaveTextContent('config.count 7 → 0');
  expect(card).not.toHaveTextContent('forged');
  const returned = await backToEdit(source);
  const revised = source.replace('"value":0', '"value":12');
  fireEvent.change(returned, { target: { value: revised } });
  await userEvent.click(screen.getByRole('button', { name: 'Preview changes' }));
  expect(screen.getByRole('region', { name: 'Proposed changes' })).toHaveTextContent('config.count 7 → 12');
  expect(close).not.toHaveBeenCalled();
  expect(fetch).not.toHaveBeenCalled();
  expect(applyPatch).not.toHaveBeenCalled();
  await userEvent.click(apply());
  expect(applyPatch).toHaveBeenCalledTimes(1);
  expect(applyPatch).toHaveBeenCalledWith(JSON.parse(revised).proposal);
  expect(close).toHaveBeenCalledOnce();
});

it('preserves pasted formatting and manual edits but discards the previous diff after an invalid edit', async () => {
  const { preview, close } = openImport();
  const source = JSON.stringify(proposal, null, 2) + '\n';
  await userEvent.paste(source);
  await userEvent.click(preview);
  expect(apply()).toBeEnabled();
  const editor = await backToEdit(source);
  const invalid = source.replace('"set_config"', '"unknown"');
  fireEvent.change(editor, { target: { value: invalid } });
  await userEvent.click(screen.getByRole('button', { name: 'Preview changes' }));
  expect(screen.getByRole('alert')).toHaveTextContent('AGENT_COMMAND_FORBIDDEN');
  expect(apply()).toBeDisabled();
  expect(screen.queryByText('config.count')).toBeNull();
  await backToEdit(invalid);
  expect(applyPatch).not.toHaveBeenCalled();
  expect(close).not.toHaveBeenCalled();
});

it('does not let the second click from Back or Preview cancel, reject or apply the proposal', async () => {
  const { preview, edit, close } = openImport();
  const source = JSON.stringify(proposal);
  edit(source);
  await userEvent.click(preview);
  await backToEdit(source);
  fireEvent.click(screen.getByRole('button', { name: 'Cancel' }), { detail: 2 });
  await userEvent.click(screen.getByRole('button', { name: 'Preview changes' }));
  fireEvent.click(screen.getByRole('button', { name: 'Reject all' }), { detail: 2 });
  fireEvent.click(apply(), { detail: 2 });
  expect(close).not.toHaveBeenCalled();
  expect(applyPatch).not.toHaveBeenCalled();
  apply().focus();
  await userEvent.keyboard('{Enter}');
  expect(applyPatch).toHaveBeenCalledOnce();
  expect(close).toHaveBeenCalledOnce();
});

it('ignores the second Preview click on the backdrop when an error shortens the card', async () => {
  const { preview, edit, close } = openImport();
  const source = JSON.stringify({ ...proposal, commands: proposal.commands[0] });
  edit(source);
  await userEvent.click(preview);
  expect(screen.getByRole('alert')).toHaveTextContent('STALE_OR_INVALID_PATCH');
  expect(apply()).toBeDisabled();
  const backdrop = screen.getByRole('dialog').previousElementSibling!;
  fireEvent.click(backdrop, { detail: 2 });
  expect(close).not.toHaveBeenCalled();
  await backToEdit(source);
  await userEvent.click(backdrop);
  expect(close).toHaveBeenCalledOnce();
  expect(applyPatch).not.toHaveBeenCalled();
});

it.each([{ draft_id: 'other' }, { contract_sha256: 'other' }])('cannot retarget a malformed proposal for %o', async mismatch => {
  const { preview, edit } = openImport();
  edit(JSON.stringify({ ...proposal, commands: proposal.commands[0], ...mismatch }));
  await userEvent.click(preview);
  expect(screen.queryByRole('button', { name: 'Back to edit' })).toBeNull();
  expect(apply()).toBeDisabled();
});

it('keeps edits on cancellation, rereads the same file and rejects its stale revision', async () => {
  const { picker, editor, preview, edit, close } = openImport();
  const source = JSON.stringify({ ...proposal, base_revision: 1 });
  const file = jsonFile(source);
  await userEvent.upload(picker, file);
  await screen.findByDisplayValue(source);
  edit('manual edit');
  fireEvent.change(picker, { target: { files: [] } });
  expect(editor).toHaveValue('manual edit');
  await userEvent.upload(picker, file);
  await screen.findByDisplayValue(source);
  await userEvent.click(preview);
  expect(screen.getByRole('alert')).toHaveTextContent('STALE_OR_INVALID_PATCH');
  expect(screen.queryByRole('button', { name: 'Back to edit' })).toBeNull();
  expect(apply()).toBeDisabled();
  await userEvent.click(screen.getByRole('button', { name: 'Reject all' }));
  expect(close).toHaveBeenCalledOnce();
  expect(applyPatch).not.toHaveBeenCalled();
});

it('checks malformed JSON and the approval flag only on preview, then reviews edited text', async () => {
  const { picker, preview, edit } = openImport();
  const invalid = '{"count":0,"count":1}';
  await userEvent.upload(picker, jsonFile(invalid));
  await screen.findByDisplayValue(invalid);
  expect(screen.queryByRole('alert')).toBeNull();
  await userEvent.click(preview);
  expect(screen.getByRole('alert')).toHaveTextContent('unique keys');
  edit(JSON.stringify({ proposal, requires_human_approval: false }));
  await userEvent.click(preview);
  expect(screen.getByRole('alert')).toHaveTextContent('human approval');
  expect(previewPatch).not.toHaveBeenCalled();
  edit(JSON.stringify(proposal));
  await userEvent.click(preview);
  expect(apply()).toBeEnabled();
  expect(applyPatch).not.toHaveBeenCalled();
});

it('uses the same byte limit for files and pasted text, rejecting oversized files before reading', async () => {
  const { picker, editor, preview, edit } = openImport();
  const read = vi.spyOn(FileReader.prototype, 'readAsArrayBuffer');
  const atLimit = 'é'.repeat(PLATFORM_AUTHORING_LIMITS.max_request_bytes / 2);
  await userEvent.upload(picker, jsonFile(atLimit + 'x'));
  expect(screen.getByRole('alert')).toHaveTextContent('2 MiB');
  expect(read).not.toHaveBeenCalled();
  edit(atLimit + 'x');
  await userEvent.click(preview);
  expect(screen.getByRole('alert')).toHaveTextContent('2 MiB');
  await userEvent.upload(picker, jsonFile(atLimit));
  await screen.findByText('File loaded');
  expect(editor).toHaveValue(atLimit);
  expect(preview).toBeEnabled();
  expect(previewPatch).not.toHaveBeenCalled();
});

it.each([
  { contents: new Uint8Array([0xc3, 0x28]), problem: 'UTF-8' },
  { contents: '   ', problem: 'empty' },
])('protects the previous text and allows paste after a file error ($problem)', async ({ contents, problem }) => {
  const { picker, editor, preview, edit } = openImport();
  edit('previous text');
  await userEvent.upload(picker, jsonFile(contents));
  expect(await screen.findByRole('alert')).toHaveTextContent(problem);
  expect(editor).toHaveValue('previous text');
  expect(preview).toBeDisabled();
  edit(JSON.stringify(proposal));
  expect(screen.queryByRole('alert')).toBeNull();
  await userEvent.click(preview);
  expect(previewPatch).toHaveBeenCalledWith(proposal);
});

it('ignores late reads after a newer file or a manual edit and cancels on close', async () => {
  const readers: FileReader[] = [];
  vi.spyOn(FileReader.prototype, 'readAsArrayBuffer').mockImplementation(function (this: FileReader) {
    readers.push(this);
  });
  function finish(reader: FileReader, text: string) {
    Object.defineProperty(reader, 'result', { value: new TextEncoder().encode(text).buffer });
    act(() => { reader.dispatchEvent(new ProgressEvent('loadend')); });
  }
  const { picker, editor, preview, edit, unmount } = openImport();
  edit(JSON.stringify(proposal));
  await userEvent.upload(picker, jsonFile('first'));
  expect(preview).toBeDisabled();
  expect(screen.getByRole('status')).toHaveTextContent('Reading');
  await userEvent.upload(picker, jsonFile('second'));
  finish(readers[1], 'second');
  finish(readers[0], 'first');
  expect(editor).toHaveValue('second');
  await userEvent.upload(picker, jsonFile('third'));
  edit('typed instead');
  finish(readers[2], 'third');
  expect(editor).toHaveValue('typed instead');
  expect(preview).toBeEnabled();
  await userEvent.upload(picker, jsonFile('fourth'));
  const abort = vi.spyOn(readers[3], 'abort');
  unmount();
  expect(abort).toHaveBeenCalledOnce();
  expect(previewPatch).not.toHaveBeenCalled();
});

it('reports unreadable files and allows manual recovery', async () => {
  vi.spyOn(FileReader.prototype, 'readAsArrayBuffer').mockImplementation(function (this: FileReader) {
    this.dispatchEvent(new ProgressEvent('error'));
    this.dispatchEvent(new ProgressEvent('loadend'));
  });
  const { picker, preview, edit } = openImport();
  await userEvent.upload(picker, jsonFile('unreadable'));
  expect(screen.getByRole('alert')).toHaveTextContent('Could not read');
  expect(preview).toBeDisabled();
  edit('recovered');
  expect(preview).toBeEnabled();
  expect(previewPatch).not.toHaveBeenCalled();
});
