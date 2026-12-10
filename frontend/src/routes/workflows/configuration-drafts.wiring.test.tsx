import { act, fireEvent, screen, waitFor, within } from '@testing-library/react';
import userEvent from '@testing-library/user-event';
import { useParams } from 'react-router-dom';
import { beforeEach, describe, expect, it, vi } from 'vitest';
import { ApiError } from '../../api/fetcher';
import { fetchSessionState } from '../../api/authClient';
import type { AuthoringTurnCreateRequest } from '../../api/periClient';
import type {
  AuthoringDraftDocument,
  AuthoringSessionResponse,
  AuthoringTurnResponse,
  AuthoringValidationResponse,
  ProjectInputRevisionListResponse,
} from '../../api/generated/models';
import { listCompatibleReferenceProfiles } from '../../api/generated/workflows/workflows';
import { ConfigurationDraftsPage } from './configuration-drafts';
import { createDraftEditorContract } from '../../features/configuration-drafts/testFixtures';
import { WORKFLOW_ID } from '../../features/input-workbench/test-fixtures';
import { renderWithRouter } from '../../test/test-utils';

const PROJECT = `prj_${'a'.repeat(32)}`;
const SID = `aas_${'b'.repeat(32)}`;
const OTHER_SID = `aas_${'c'.repeat(32)}`;
const DIGEST = 'ab'.repeat(32);
const PROPOSAL = `prop_${'d'.repeat(32)}`;
const TURN = `atr_${'e'.repeat(32)}`;
const SECRET_PATH = '/tmp/should-not-render/samples.tsv';

const authoring = vi.hoisted(() => ({
  listProjects: vi.fn(),
  listSamples: vi.fn(),
  listInputRevisions: vi.fn(),
  listSessions: vi.fn(),
  createSession: vi.fn(),
  getSession: vi.fn(),
  saveDraft: vi.fn(),
  openConnection: vi.fn(),
  closeConnection: vi.fn(),
  createTurn: vi.fn(),
  getTurn: vi.fn(),
  listReceipts: vi.fn(),
  adopt: vi.fn(),
  reject: vi.fn(),
  validate: vi.fn(),
}));

vi.mock('../../api/generated/authoring/authoring', () => ({
  authoringListProjects: authoring.listProjects,
  authoringListProjectSamples: authoring.listSamples,
  authoringListProjectInputRevisions: authoring.listInputRevisions,
  authoringListSessions: authoring.listSessions,
  authoringCreateSession: authoring.createSession,
  authoringGetSession: authoring.getSession,
  authoringSaveDraft: authoring.saveDraft,
  authoringListReceipts: authoring.listReceipts,
  authoringAdoptProposal: authoring.adopt,
  authoringRejectProposal: authoring.reject,
  authoringValidateDraft: authoring.validate,
}));

vi.mock('../../api/periClient', () => ({
  authoringOpenConnection: authoring.openConnection,
  authoringCloseConnection: authoring.closeConnection,
  authoringCreateTurn: authoring.createTurn,
  authoringGetTurn: authoring.getTurn,
}));

vi.mock('../../api/generated/workflows/workflows', () => ({
  getWorkflowSchema: vi.fn(async () => ({
    ok: true,
    workflow_id: WORKFLOW_ID,
    schema: createDraftEditorContract(),
    issues: [],
  })),
  listCompatibleReferenceProfiles: vi.fn(async () => ({
    ok: true,
    workflow_id: WORKFLOW_ID,
    profiles: [],
    issues: [],
  })),
}));

vi.mock('../../api/authClient', async () => {
  const actual = await vi.importActual<typeof import('../../api/authClient')>(
    '../../api/authClient',
  );
  return {
    ...actual,
    fetchSessionState: vi.fn(async () => ({
      ok: true,
      setup_required: false,
      authenticated: true,
      peri_enabled: true,
      principal: { user_id: 'user-1', username: 'ada', role: 'admin' },
    })),
  };
});

vi.mock('@uiw/react-codemirror', () => ({
  default: ({
    value,
    onChange,
  }: {
    value: string;
    onChange: (text: string) => void;
  }) => (
    <textarea
      aria-label="Advanced config YAML"
      value={value}
      onChange={(event) => onChange(event.target.value)}
    />
  ),
}));

describe('configuration draft API wiring', () => {
  beforeEach(() => {
    vi.clearAllMocks();
    authoring.listProjects.mockResolvedValue({
      ok: true,
      projects: [{ project_id: PROJECT, display_name: 'Alpha project' }],
    });
    authoring.listSamples.mockResolvedValue({ ok: true, samples: [] });
    authoring.listInputRevisions.mockImplementation(async (projectId: string) => ({
      ok: true as const,
      project_id: projectId,
      revisions: [],
      next_cursor: null,
    }));
    authoring.listSessions.mockResolvedValue({
      ok: true,
      sessions: [summary(SID), summary(OTHER_SID, 2)],
    });
    authoring.getSession.mockImplementation(async (sid: string) =>
      sid === OTHER_SID ? draftSession(OTHER_SID, { limit: 8 }) : draftSession(SID, { limit: 4 }),
    );
    authoring.getTurn.mockRejectedValue(new ApiError(404, 'NOT_FOUND', 'missing'));
    authoring.listReceipts.mockImplementation(async (sid: string) => ({
      ok: true as const,
      sid,
      draft_state: 'active' as const,
      receipts: [],
      next_cursor: null,
    }));
  });

  it('keeps manual drafts available without calling disabled Peri routes', async () => {
    vi.mocked(fetchSessionState).mockResolvedValueOnce({
      ok: true,
      setup_required: false,
      authenticated: true,
      peri_enabled: false,
      principal: { user_id: 'user-1', username: 'ada', role: 'admin' },
    });
    authoring.listReceipts.mockResolvedValue({
      ok: true,
      sid: SID,
      draft_state: 'active',
      receipts: [receiptEntry(TURN)],
      next_cursor: null,
    });
    renderPage();
    await openDraft(SID);
    expect(await screen.findByLabelText('Local limit')).toHaveValue(4);
    expect(screen.queryByRole('button', { name: 'Connect assistant' })).toBeNull();
    expect(screen.queryByRole('button', { name: 'Request suggestion' })).toBeNull();
    expect(screen.queryByRole('heading', { name: 'Peri run actions' })).toBeNull();
    expect(screen.getByRole('button', { name: 'Validate draft' })).toBeEnabled();
    expect(authoring.openConnection).not.toHaveBeenCalled();
    expect(authoring.createTurn).not.toHaveBeenCalled();
    expect(authoring.getTurn).not.toHaveBeenCalled();
  });

  it('restores a draft after sign-in without opening the assistant', async () => {
    renderPage();
    await openDraft(SID);
    expect(await screen.findByLabelText('Local limit')).toHaveValue(4);
    expect(screen.getByText(/draft is still here after signing in/i)).toBeInTheDocument();
    expect(screen.queryByText(SECRET_PATH)).not.toBeInTheDocument();
    expect(document.querySelector('input[type="file"]')).toBeNull();
    expect(authoring.openConnection).not.toHaveBeenCalled();
    expect(authoring.createTurn).not.toHaveBeenCalled();
    expect(authoring.createSession).not.toHaveBeenCalled();
  });

  it('keeps unsaved edits when save conflicts or the response is lost', async () => {
    const user = userEvent.setup();
    renderPage();
    await openDraft(SID);
    await editLimit(user, '5');
    authoring.saveDraft.mockRejectedValueOnce(new ApiError(409, 'STALE_DRAFT', 'raw server text'));
    await user.click(screen.getByRole('button', { name: 'Save edits' }));
    expect(await screen.findByText(/draft changed on the server/i)).toBeInTheDocument();
    expect(screen.getByText(/nothing is overwritten/i)).toBeInTheDocument();
    expect(screen.getByLabelText('Local limit')).toHaveValue(5);
    expect(authoring.saveDraft).toHaveBeenCalledTimes(1);
    expect(authoring.saveDraft.mock.calls[0]?.[1]).toMatchObject({ expected_revision: 1 });

    authoring.saveDraft.mockRejectedValueOnce(new TypeError('socket lost'));
    authoring.getSession.mockResolvedValueOnce(draftSession(SID, { limit: 5 }));
    await user.click(screen.getByRole('button', { name: 'Save edits' }));
    expect(
      await screen.findByText(
        'The save response was not confirmed. These edits are still unsaved.',
      ),
    ).toBeInTheDocument();
    expect(screen.getByLabelText('Local limit')).toHaveValue(5);
    expect(authoring.saveDraft).toHaveBeenCalledTimes(2);
  });

  it('keeps manual save available when the assistant bridge is unavailable', async () => {
    const user = userEvent.setup();
    renderPage();
    await openDraft(SID);
    authoring.openConnection.mockRejectedValueOnce(
      new ApiError(503, 'BRIDGE_UNAVAILABLE', 'raw bridge text'),
    );
    await user.click(screen.getByRole('button', { name: 'Connect assistant' }));
    expect(await screen.findByText('Assistant unavailable')).toBeInTheDocument();
    expect(screen.queryByText('Assistant available')).not.toBeInTheDocument();
    expect(screen.getByRole('button', { name: 'Validate draft' })).toBeEnabled();
    await editLimit(user, '6');
    expect(screen.getByRole('button', { name: 'Save edits' })).toBeEnabled();
  });

  it('adopts and rejects with the server digest and does not adopt an explanation', async () => {
    const user = userEvent.setup();
    renderPage();
    await openDraft(SID);
    await connectReady();
    await user.click(screen.getByRole('radio', { name: 'Explain a validation issue' }));
    expect(screen.getByText('Select a sample revision.')).toBeInTheDocument();
    authoring.createTurn.mockResolvedValueOnce(explanationTurn());
    await user.click(screen.getByRole('button', { name: 'Request suggestion' }));
    expect(
      within(await screen.findByRole('list', { name: 'Explanation reasons' })).getByText(
        'Select a sample revision.',
      ),
    ).toBeInTheDocument();
    expect(screen.queryByRole('button', { name: 'Adopt suggestion' })).not.toBeInTheDocument();
    const explainBody = authoring.createTurn.mock.calls[0]?.[1] as AuthoringTurnCreateRequest;
    expect(explainBody.question).toEqual({
      intent: 'explain_issues',
      field_tokens: [],
      preferences: [],
    });
    expect(JSON.stringify(explainBody)).not.toMatch(/SAMPLE_SELECTION_REQUIRED/);

    await user.click(screen.getByRole('radio', { name: 'Suggest values' }));
    await user.click(screen.getByRole('checkbox', { name: 'Example limit' }));
    await user.type(screen.getByRole('textbox', { name: /Preferred value/ }), '0');
    authoring.createTurn.mockResolvedValueOnce(proposalTurn());
    await user.click(screen.getByRole('button', { name: 'Request suggestion' }));
    expect(await screen.findByRole('button', { name: 'Adopt suggestion' })).toBeEnabled();
    authoring.adopt.mockResolvedValueOnce({
      ok: true,
      replayed: false,
      adoption_receipt: {
        proposal_id: PROPOSAL,
        base_revision: 1,
        result_revision: 2,
        changed: true,
        adopted_at: '2026-11-10T00:00:00Z',
        draft_expires_at: '2026-11-17T00:00:00Z',
      },
      draft_state: 'active',
      draft_revision: 2,
      expires_at: '2026-11-17T00:00:00Z',
      purge_after: '2026-11-24T00:00:00Z',
    });
    authoring.getTurn.mockResolvedValueOnce({ ...proposalTurn(), proposal_state: 'adopted', adoptable: false });
    authoring.getSession.mockResolvedValueOnce({
      ...draftSession(SID, { limit: 4 }, { draft_revision: 2 }),
      connection: { state: 'ready' },
      requires_new_connection: false,
    });
    await user.click(screen.getByRole('button', { name: 'Adopt suggestion' }));
    await waitFor(() => expect(authoring.adopt).toHaveBeenCalledTimes(1));
    expect(authoring.adopt.mock.calls[0]?.[2]).toEqual({
      expected_revision: 1,
      proposal_digest: DIGEST,
    });
    expect(await screen.findByText('Suggestion adopted.')).toBeInTheDocument();

    authoring.createTurn.mockResolvedValueOnce(proposalTurn());
    await user.click(screen.getByRole('button', { name: 'Request suggestion' }));
    expect(await screen.findByRole('button', { name: 'Reject suggestion' })).toBeEnabled();
    authoring.reject.mockResolvedValueOnce({
      ...proposalTurn(),
      proposal_state: 'rejected',
      adoptable: false,
    });
    await user.click(screen.getByRole('button', { name: 'Reject suggestion' }));
    expect(await screen.findByText(/suggestion rejected/i)).toBeInTheDocument();
    expect(authoring.reject.mock.calls[0]?.[2]).toEqual({ proposal_digest: DIGEST });
  });

  it('replays the same suggestion request after a lost response and ignores a late one', async () => {
    const user = userEvent.setup();
    const bodies: AuthoringTurnCreateRequest[] = [];
    authoring.createTurn.mockImplementation(async (_sid: string, body: AuthoringTurnCreateRequest) => {
      bodies.push(structuredClone(body));
      if (bodies.length === 1) throw new TypeError('lost');
      return proposalTurn();
    });
    renderPage();
    await openDraft(SID);
    await connectReady();
    await user.click(screen.getByRole('radio', { name: 'Suggest values' }));
    await user.click(screen.getByRole('checkbox', { name: 'Example limit' }));
    await user.click(screen.getByRole('button', { name: 'Request suggestion' }));
    expect(await screen.findByText(/nothing was marked complete/i)).toBeInTheDocument();
    await user.click(screen.getByRole('button', { name: 'Check this request' }));
    await screen.findByRole('button', { name: 'Adopt suggestion' });
    expect(bodies).toHaveLength(2);
    expect(bodies[1]).toEqual(bodies[0]);
  });

  it('ignores a suggestion response that arrives after switching drafts', async () => {
    const user = userEvent.setup();
    let resolveLate: (value: AuthoringTurnResponse) => void = () => undefined;
    authoring.createTurn.mockImplementation(
      () =>
        new Promise<AuthoringTurnResponse>((resolve) => {
          resolveLate = resolve;
        }),
    );
    renderPage();
    await openDraft(SID);
    await connectReady();
    await user.click(screen.getByRole('radio', { name: 'Suggest values' }));
    await user.click(screen.getByRole('checkbox', { name: 'Example limit' }));
    await user.click(screen.getByRole('button', { name: 'Request suggestion' }));
    await user.click(screen.getByRole('button', { name: /revision 2/ }));
    resolveLate(proposalTurn(77));
    expect(await screen.findByLabelText('Local limit')).toHaveValue(8);
    expect(screen.queryByText('77')).not.toBeInTheDocument();
  });

  it('does not present an old validation result as current after an edit', async () => {
    const user = userEvent.setup();
    authoring.validate.mockResolvedValueOnce({
      draft_revision: 1,
      ok: true,
      snapshot: null,
    } satisfies AuthoringValidationResponse);
    renderPage();
    await openDraft(SID);
    await user.click(screen.getByRole('button', { name: 'Validate draft' }));
    expect(await screen.findByText(/no execution snapshot/i)).toBeInTheDocument();
    await editLimit(user, '3');
    expect(await screen.findByText(/not for the current draft/i)).toBeInTheDocument();
    expect(screen.queryByText(/no execution snapshot/i)).not.toBeInTheDocument();
    expect(screen.queryByText(/validation finished/i)).not.toBeInTheDocument();
  });

  it('distinguishes an expired draft from a missing one', async () => {
    const user = userEvent.setup();
    authoring.listSessions.mockResolvedValue({
      ok: true,
      sessions: [
        { ...summary(SID), draft_state: 'expired' },
        summary(OTHER_SID, 2),
      ],
    });
    authoring.getSession.mockImplementation(async (sid: string) => {
      if (sid === SID) {
        return {
          ...draftSession(SID, { limit: 4 }),
          draft_state: 'expired',
          draft: null,
        };
      }
      throw new ApiError(404, 'NOT_FOUND', 'raw missing text');
    });
    renderPage();
    await user.click(await screen.findByRole('button', { name: /Expired/ }));
    expect(await screen.findByText(/configuration is hidden/i)).toBeInTheDocument();
    expect(screen.queryByLabelText('Local limit')).not.toBeInTheDocument();
    await user.click(screen.getByRole('button', { name: /revision 2/ }));
    expect(await screen.findByText(/not available/i)).toBeInTheDocument();
    expect(screen.queryByText(/raw missing text/i)).not.toBeInTheDocument();
  });

  it('discards back to the saved draft instead of the pre-save value', async () => {
    const user = userEvent.setup();
    authoring.saveDraft.mockImplementation(async (_sid: string, body: { expected_revision: number; config: { limit: number } }) =>
      draftSession(SID, { limit: body.config.limit }, { draft_revision: body.expected_revision + 1 }),
    );
    renderPage();
    await openDraft(SID);
    await editLimit(user, '5');
    await user.click(screen.getByRole('button', { name: 'Save edits' }));
    await waitFor(() => {
      expect(screen.queryByText('You have unsaved edits. They are not saved, adopted, or validated.')).not.toBeInTheDocument();
    });
    await editLimit(user, '6');
    await user.click(screen.getByRole('button', { name: 'Discard edits' }));
    expect(await screen.findByLabelText('Local limit')).toHaveValue(5);
    expect(authoring.saveDraft).toHaveBeenCalledTimes(1);
  });

  it('does not adopt another client sample selection when the save response is lost', async () => {
    const user = userEvent.setup();
    const sampleA = `smpr_${'1'.repeat(32)}`;
    const sampleB = `smpr_${'2'.repeat(32)}`;
    authoring.listSamples.mockResolvedValue({
      ok: true,
      samples: [
        { sample_id: `smp_${'a'.repeat(32)}`, sample_revision_id: sampleA, display_name: 'Sample A' },
        { sample_id: `smp_${'b'.repeat(32)}`, sample_revision_id: sampleB, display_name: 'Sample B' },
      ],
    });
    renderPage();
    await openDraft(SID);
    await user.click(screen.getByRole('checkbox', { name: 'Sample A' }));
    const competing = draftSession(SID, { limit: 4 }, { draft_revision: 2 });
    competing.draft!.sample_revision_ids = [sampleB];
    authoring.saveDraft.mockRejectedValueOnce(new TypeError('response lost'));
    authoring.getSession.mockResolvedValueOnce(competing);
    await user.click(screen.getByRole('button', { name: 'Save edits' }));
    expect(await screen.findByText(/nothing is overwritten/i)).toBeInTheDocument();
    expect(screen.getByRole('checkbox', { name: 'Sample A' })).toBeChecked();
    expect(screen.getByRole('checkbox', { name: 'Sample B' })).not.toBeChecked();
    expect(screen.getByRole('button', { name: 'Save edits' })).toBeEnabled();
    expect(screen.queryByText(SECRET_PATH)).not.toBeInTheDocument();
    expect(authoring.saveDraft.mock.calls[0]?.[1]).toMatchObject({
      sample_revision_ids: [sampleA],
    });
    await user.click(screen.getByRole('button', { name: 'Reload server draft' }));
    expect(screen.getByRole('checkbox', { name: 'Sample B' })).toBeChecked();
    expect(screen.getByRole('checkbox', { name: 'Sample A' })).not.toBeChecked();
  });

  it('keeps the sent reference and file selections when a lost save reads a different draft', async () => {
    const user = userEvent.setup();
    const referenceA = `refpr_${'a'.repeat(32)}`;
    const referenceB = `refpr_${'b'.repeat(32)}`;
    vi.mocked(listCompatibleReferenceProfiles).mockResolvedValue({
      ok: true,
      workflow_id: WORKFLOW_ID,
      profiles: [referenceProfile(referenceA, 'Reference A'), referenceProfile(referenceB, 'Reference B')],
      issues: [],
    });
    renderPage();
    await openDraft(SID);
    await user.selectOptions(screen.getByLabelText('Reference profile'), referenceA);
    const competing = draftSession(SID, { limit: 4 }, { draft_revision: 2 });
    competing.draft!.reference_profile_revision_id = referenceB;
    competing.draft!.input_selections = [
      {
        input_use_key: 'reads',
        occurrence: 0,
        input_file_revision_ids: [`ifr_${'3'.repeat(32)}`],
      },
    ];
    authoring.saveDraft.mockRejectedValueOnce(new TypeError('response lost'));
    authoring.getSession.mockResolvedValueOnce(competing);
    await user.click(screen.getByRole('button', { name: 'Save edits' }));
    expect(await screen.findByText(/nothing is overwritten/i)).toBeInTheDocument();
    expect(screen.getByLabelText('Reference profile')).toHaveValue(referenceA);
    expect(screen.queryByText(/server-managed file selections/i)).not.toBeInTheDocument();
    expect(screen.getByRole('button', { name: 'Save edits' })).toBeEnabled();
    expect(authoring.saveDraft.mock.calls[0]?.[1]).toMatchObject({
      reference_profile_revision_id: referenceA,
      input_selections: [],
    });
  });

  it('restores a lost save when the readback matches the full draft', async () => {
    const user = userEvent.setup();
    renderPage();
    await openDraft(SID);
    await editLimit(user, '5');
    authoring.saveDraft.mockRejectedValueOnce(new TypeError('response lost'));
    authoring.getSession.mockResolvedValueOnce(
      draftSession(SID, { limit: 5 }, { draft_revision: 2 }),
    );
    await user.click(screen.getByRole('button', { name: 'Save edits' }));
    await waitFor(() =>
      expect(screen.getByRole('button', { name: 'Save edits' })).toBeDisabled(),
    );
    expect(screen.queryByText(/not confirmed/i)).not.toBeInTheDocument();
    await editLimit(user, '6');
    await user.click(screen.getByRole('button', { name: 'Discard edits' }));
    expect(await screen.findByLabelText('Local limit')).toHaveValue(5);
  });

  it('keeps edits made while a lost save is being checked', async () => {
    const user = userEvent.setup();
    let rejectSave: (error: Error) => void = () => undefined;
    authoring.saveDraft.mockImplementationOnce(
      () =>
        new Promise((_resolve, reject) => {
          rejectSave = reject;
        }),
    );
    renderPage();
    await openDraft(SID);
    await editLimit(user, '5');
    await user.click(screen.getByRole('button', { name: 'Save edits' }));
    await editLimit(user, '6');
    authoring.getSession.mockResolvedValueOnce(
      draftSession(SID, { limit: 5 }, { draft_revision: 2 }),
    );
    await act(async () => {
      rejectSave(new TypeError('response lost'));
    });
    expect(await screen.findByLabelText('Local limit')).toHaveValue(6);
    expect(screen.getByRole('button', { name: 'Save edits' })).toBeEnabled();
    expect(screen.getByRole('button', { name: 'Validate draft' })).toBeDisabled();
  });

  it('does not let a stale validation release the next draft operation', async () => {
    const user = userEvent.setup();
    let finishValidation: (value: AuthoringValidationResponse) => void = () => undefined;
    authoring.validate.mockImplementationOnce(
      () =>
        new Promise((resolve) => {
          finishValidation = resolve;
        }),
    );
    authoring.createTurn.mockImplementationOnce(() => new Promise(() => undefined));
    renderPage();
    await openDraft(SID);
    await user.click(screen.getByRole('button', { name: 'Validate draft' }));
    expect(authoring.validate).toHaveBeenCalledTimes(1);
    await openDraft(OTHER_SID);
    await connectReady();
    await user.click(screen.getByRole('radio', { name: 'Suggest values' }));
    await user.click(screen.getByRole('checkbox', { name: 'Other limit' }));
    await user.click(screen.getByRole('button', { name: 'Request suggestion' }));
    expect(authoring.createTurn).toHaveBeenCalledTimes(1);
    fireEvent.click(screen.getByRole('button', { name: 'Close assistant' }));
    expect(authoring.closeConnection).not.toHaveBeenCalled();
    await act(async () => {
      finishValidation({ draft_revision: 1, ok: true, snapshot: null });
    });
    fireEvent.click(screen.getByRole('button', { name: 'Close assistant' }));
    expect(authoring.closeConnection).not.toHaveBeenCalled();
    expect(screen.getByLabelText('Local limit')).toHaveValue(8);
  });

  it('does not let a stale create release the next draft operation', async () => {
    const user = userEvent.setup();
    const createdSid = `aas_${'e'.repeat(32)}`;
    let finishCreate: (value: AuthoringSessionResponse) => void = () => undefined;
    authoring.createSession.mockImplementationOnce(
      () =>
        new Promise((resolve) => {
          finishCreate = resolve;
        }),
    );
    authoring.createTurn.mockImplementationOnce(() => new Promise(() => undefined));
    renderPage();
    await openDraft(SID);
    await user.click(screen.getByRole('button', { name: 'New draft' }));
    expect(authoring.createSession).toHaveBeenCalledTimes(1);
    await openDraft(OTHER_SID);
    await connectReady();
    await user.click(screen.getByRole('radio', { name: 'Suggest values' }));
    await user.click(screen.getByRole('checkbox', { name: 'Other limit' }));
    await user.click(screen.getByRole('button', { name: 'Request suggestion' }));
    expect(authoring.createTurn).toHaveBeenCalledTimes(1);
    await act(async () => {
      finishCreate(draftSession(createdSid, { limit: 1 }));
    });
    fireEvent.click(screen.getByRole('button', { name: 'Close assistant' }));
    expect(authoring.closeConnection).not.toHaveBeenCalled();
    expect(screen.getByLabelText('Local limit')).toHaveValue(8);
    expect(authoring.createTurn.mock.calls[0]?.[0]).toBe(OTHER_SID);
  });

  it('explains that sample revisions are not workflow sample rows', async () => {
    const user = userEvent.setup();
    const session = draftSession(SID, { limit: 4 });
    session.draft!.samples = null;
    authoring.getSession.mockImplementation(async (sid: string) =>
      sid === OTHER_SID ? draftSession(OTHER_SID, { limit: 8 }) : session,
    );
    renderPage();
    await openDraft(SID);
    expect(screen.getByText(/no workflow sample rows/i)).toBeInTheDocument();
    expect(screen.queryByText(SECRET_PATH)).not.toBeInTheDocument();
    expect(document.querySelector('input[type="file"]')).toBeNull();
    authoring.validate.mockRejectedValueOnce(
      new ApiError(409, 'ENCODE_REFERENCE_BINDING_CONFLICT', 'raw server text', [
        {
          code: 'ENCODE_REFERENCE_BINDING_CONFLICT',
          message: 'ENCODE reference binding is unavailable.',
        },
      ]),
    );
    await user.click(screen.getByRole('button', { name: 'Validate draft' }));
    expect(await screen.findByText(/ENCODE reference binding is unavailable/i)).toBeInTheDocument();
    expect(screen.getAllByText(/no workflow sample rows/i).length).toBeGreaterThan(1);
    expect(screen.queryByText(/raw server text/i)).not.toBeInTheDocument();
  });

  it('shows an adopted record without connecting or offering it for adoption', async () => {
    authoring.listReceipts.mockImplementation(async (sid: string) => ({
      ok: true as const,
      sid,
      draft_state: 'active' as const,
      receipts: [receiptEntry(TURN)],
      next_cursor: null,
    }));
    authoring.getTurn.mockImplementation(async (_sid: string, turnId: string) =>
      turnId === TURN ? adoptedTurn() : Promise.reject(new ApiError(404, 'NOT_FOUND', 'missing')),
    );
    renderPage();
    await openDraft(SID);
    const record = await screen.findByRole('article', { name: 'Adopted record' });
    expect(record).toHaveTextContent(/already adopted|Adopted /i);
    expect(within(record).getByRole('cell', { name: '4' })).toBeInTheDocument();
    expect(within(record).queryByRole('button', { name: 'Adopt suggestion' })).not.toBeInTheDocument();
    expect(screen.getByText(/not a suggestion you can adopt again/i)).toBeInTheDocument();
    expect(authoring.openConnection).not.toHaveBeenCalled();
    expect(authoring.adopt).not.toHaveBeenCalled();
    expect(authoring.listReceipts.mock.calls[0]?.[1]).toEqual({ limit: 20 });
    expect(authoring.listReceipts.mock.calls[0]?.[1]).not.toHaveProperty('cursor');
  });

  it('pages adopted records with the returned cursor', async () => {
    const user = userEvent.setup();
    const secondTurn = `atr_${'f'.repeat(32)}`;
    authoring.listReceipts
      .mockResolvedValueOnce({
        ok: true,
        sid: SID,
        draft_state: 'active',
        receipts: [receiptEntry(TURN)],
        next_cursor: 'cursor-2',
      })
      .mockResolvedValueOnce({
        ok: true,
        sid: SID,
        draft_state: 'active',
        receipts: [receiptEntry(secondTurn, 3)],
        next_cursor: null,
      });
    authoring.getTurn.mockImplementation(async (_sid: string, turnId: string) =>
      adoptedTurn(turnId === secondTurn ? 9 : 2, turnId),
    );
    renderPage();
    await openDraft(SID);
    expect(await screen.findByRole('cell', { name: '2' })).toBeInTheDocument();
    await user.click(screen.getByRole('button', { name: 'Next adopted changes' }));
    expect(await screen.findByRole('cell', { name: '9' })).toBeInTheDocument();
    expect(authoring.listReceipts.mock.calls[1]?.[1]).toEqual({
      cursor: 'cursor-2',
      limit: 20,
    });
    expect(screen.queryByRole('cell', { name: '2' })).not.toBeInTheDocument();
  });

  it('drops a receipt response that arrives after another draft is opened', async () => {
    let resolveFirst: (value: {
      ok: true;
      sid: string;
      draft_state: 'active';
      receipts: ReturnType<typeof receiptEntry>[];
      next_cursor: null;
    }) => void = () => undefined;
    authoring.listReceipts.mockImplementation(
      (sid: string) =>
        new Promise((resolve) => {
          if (sid === SID) resolveFirst = resolve;
          else {
            resolve({
              ok: true,
              sid,
              draft_state: 'active',
              receipts: [],
              next_cursor: null,
            });
          }
        }),
    );
    renderPage();
    await openDraft(SID);
    await openDraft(OTHER_SID);
    resolveFirst({
      ok: true,
      sid: SID,
      draft_state: 'active',
      receipts: [receiptEntry(TURN, 77)],
      next_cursor: null,
    });
    expect(await screen.findByText(/no adopted changes are recorded/i)).toBeInTheDocument();
    expect(screen.queryByRole('cell', { name: '77' })).not.toBeInTheDocument();
    expect(screen.getByLabelText('Local limit')).toHaveValue(8);
  });

  it('separates an empty receipt list, a failed load, and a removed draft', async () => {
    const user = userEvent.setup();
    renderPage();
    await openDraft(SID);
    expect(await screen.findByText(/no adopted changes are recorded/i)).toBeInTheDocument();

    authoring.listReceipts.mockRejectedValueOnce(
      new ApiError(500, 'INTERNAL', 'raw receipt failure'),
    );
    await user.click(screen.getByRole('button', { name: /revision 2/ }));
    const failed = await screen.findByLabelText('Adopted changes');
    expect(within(failed).getByRole('alert')).toHaveTextContent('The request was not accepted.');
    expect(screen.queryByText(/raw receipt failure/i)).not.toBeInTheDocument();

    authoring.listReceipts.mockRejectedValueOnce(
      new ApiError(404, 'NOT_FOUND', 'raw purged text'),
    );
    await user.click(screen.getByRole('button', { name: 'Try adopted changes again' }));
    expect(
      await within(screen.getByLabelText('Adopted changes')).findByText(
        'That configuration draft is not available.',
      ),
    ).toBeInTheDocument();
    expect(screen.queryByText(/raw purged text/i)).not.toBeInTheDocument();
  });

  it('keeps adopted records visible after the draft expires', async () => {
    authoring.listSessions.mockResolvedValue({
      ok: true,
      sessions: [{ ...summary(SID), draft_state: 'expired' }],
    });
    authoring.getSession.mockImplementation(async (sid: string) => ({
      ...draftSession(sid, { limit: 4 }),
      draft_state: 'expired' as const,
      draft: null,
    }));
    authoring.listReceipts.mockImplementation(async (sid: string) => ({
      ok: true as const,
      sid,
      draft_state: 'expired' as const,
      receipts: [receiptEntry(TURN)],
      next_cursor: null,
    }));
    authoring.getTurn.mockResolvedValue(adoptedTurn());
    renderPage();
    await userEvent.setup().click(await screen.findByRole('button', { name: /Expired/ }));
    expect(await screen.findByText(/configuration is hidden/i)).toBeInTheDocument();
    expect(await screen.findByRole('cell', { name: '4' })).toBeInTheDocument();
    expect(screen.getByText(/stay here until the draft is removed/i)).toBeInTheDocument();
    expect(screen.queryByLabelText('Local limit')).not.toBeInTheDocument();
    expect(authoring.openConnection).not.toHaveBeenCalled();
  });

  it('asks before leaving an unsaved sample plan', async () => {
    const user = userEvent.setup();
    const sampleA = `smpr_${'1'.repeat(32)}`;
    authoring.listSamples.mockResolvedValue({
      ok: true,
      samples: [projectSample(sampleA, 'Sample A')],
    });
    renderPage();
    await openDraft(SID);
    expect(await screen.findByText(/no admitted input revisions/i)).toBeInTheDocument();
    expect(document.querySelector('input[type="file"]')).toBeNull();
    expect(screen.queryByRole('textbox', { name: /fastq/i })).not.toBeInTheDocument();
    await user.selectOptions(screen.getByLabelText('Add a sample revision to the plan'), sampleA);
    await user.selectOptions(screen.getByLabelText('Sample A layout'), 'SE');
    await user.click(screen.getByRole('button', { name: /revision 2/ }));
    expect(await screen.findByRole('dialog')).toBeInTheDocument();
    expect(authoring.saveDraft).not.toHaveBeenCalled();
  });

  it('keeps the original suggestion id when a second click arrives before the response', async () => {
    const user = userEvent.setup();
    const bodies: AuthoringTurnCreateRequest[] = [];
    let failFirst: () => void = () => undefined;
    authoring.createTurn.mockImplementation((_sid: string, body: AuthoringTurnCreateRequest) => {
      bodies.push(structuredClone(body));
      return new Promise((resolve, reject) => {
        if (bodies.length === 1) failFirst = () => reject(new TypeError('lost'));
        else resolve(proposalTurn());
      });
    });
    renderPage();
    await openDraft(SID);
    await connectReady();
    await user.click(screen.getByRole('radio', { name: 'Suggest values' }));
    await user.click(screen.getByRole('checkbox', { name: 'Example limit' }));
    const request = screen.getByRole('button', { name: 'Request suggestion' });
    await user.click(request);
    await user.click(request);
    failFirst();
    await user.click(await screen.findByRole('button', { name: 'Check this request' }));
    await screen.findByRole('button', { name: 'Adopt suggestion' });
    expect(bodies).toHaveLength(2);
    expect(bodies[1]?.client_turn_id).toBe(bodies[0]?.client_turn_id);
    expect(bodies[1]?.question).toEqual(bodies[0]?.question);
  });

  it('replays an in-flight adoption instead of a later reject click', async () => {
    const user = userEvent.setup();
    let failAdopt: () => void = () => undefined;
    authoring.adopt.mockImplementation(
      () => new Promise((_resolve, reject) => {
        failAdopt = () => reject(new TypeError('lost'));
      }),
    );
    renderPage();
    await openDraft(SID);
    await connectReady();
    await user.click(screen.getByRole('radio', { name: 'Suggest values' }));
    await user.click(screen.getByRole('checkbox', { name: 'Example limit' }));
    authoring.createTurn.mockResolvedValueOnce(proposalTurn());
    await user.click(screen.getByRole('button', { name: 'Request suggestion' }));
    await user.click(await screen.findByRole('button', { name: 'Adopt suggestion' }));
    await user.click(screen.getByRole('button', { name: 'Reject suggestion' }));
    failAdopt();
    authoring.adopt.mockResolvedValueOnce({
      ok: true,
      replayed: true,
      adoption_receipt: {
        proposal_id: PROPOSAL,
        base_revision: 1,
        result_revision: 2,
        changed: true,
        adopted_at: '2026-11-10T00:00:00Z',
        draft_expires_at: '2026-11-17T00:00:00Z',
      },
      draft_state: 'active',
      draft_revision: 2,
      expires_at: '2026-11-17T00:00:00Z',
      purge_after: '2026-11-24T00:00:00Z',
    });
    authoring.getTurn.mockResolvedValue({ ...proposalTurn(), proposal_state: 'adopted', adoptable: false });
    await user.click(await screen.findByRole('button', { name: 'Refresh server status' }));
    await waitFor(() => expect(authoring.adopt).toHaveBeenCalledTimes(2));
    expect(authoring.reject).not.toHaveBeenCalled();
  });

  it('saves from the leave dialog without treating the click as the document', async () => {
    const user = userEvent.setup();
    authoring.saveDraft.mockImplementation(async (_sid: string, body: { config: { limit: number }; expected_revision: number }) =>
      draftSession(SID, { limit: body.config.limit }, { draft_revision: body.expected_revision + 1 }),
    );
    const view = renderWithRouter(
      [
        { path: '/workflows/:workflowId/configuration-drafts', element: <DraftRoute /> },
        { path: '/elsewhere', element: <p>Elsewhere</p> },
      ],
      { initialEntries: [`/workflows/${WORKFLOW_ID}/configuration-drafts`] },
    );
    await openDraft(SID);
    await editLimit(user, '5');
    await view.router.navigate('/elsewhere');
    const dialog = await screen.findByText(/cancel keeps the edits/i);
    await user.click(dialog.parentElement!.querySelector('button') as HTMLButtonElement);
    await waitFor(() => expect(authoring.saveDraft).toHaveBeenCalledTimes(1));
    expect(authoring.saveDraft.mock.calls[0]?.[1]).toMatchObject({
      expected_revision: 1,
      config: { limit: 5 },
    });
    expect(view.router.state.location.pathname).toBe(
      `/workflows/${WORKFLOW_ID}/configuration-drafts`,
    );
    expect(screen.queryByText(/cannot be sent/i)).not.toBeInTheDocument();
  });

  it('asks before a project change discards unsaved edits', async () => {
    const user = userEvent.setup();
    const beta = `prj_${'d'.repeat(32)}`;
    authoring.listProjects.mockResolvedValue({
      ok: true,
      projects: [
        { project_id: PROJECT, display_name: 'Alpha project' },
        { project_id: beta, display_name: 'Beta project' },
      ],
    });
    renderPage();
    await openDraft(SID);
    await editLimit(user, '5');
    await user.selectOptions(screen.getByRole('combobox', { name: 'Project' }), beta);
    expect(await screen.findByText(/cancel keeps the edits/i)).toBeInTheDocument();
    await user.click(screen.getByRole('button', { name: 'Cancel' }));
    expect(screen.getByRole('combobox', { name: 'Project' })).toHaveValue(PROJECT);
    expect(screen.getByLabelText('Local limit')).toHaveValue(5);
    await user.selectOptions(screen.getByRole('combobox', { name: 'Project' }), beta);
    const dialog = await screen.findByText(/cancel keeps the edits/i);
    await user.click(
      within(dialog.parentElement as HTMLElement).getByRole('button', { name: 'Discard edits' }),
    );
    expect(screen.getByRole('combobox', { name: 'Project' })).toHaveValue(beta);
  });

  it('does not leave the next draft stuck while an old connection finishes', async () => {
    const user = userEvent.setup();
    let finish: (value: unknown) => void = () => undefined;
    authoring.openConnection.mockImplementation(
      () => new Promise((resolve) => {
        finish = resolve;
      }),
    );
    renderPage();
    await openDraft(SID);
    await user.click(screen.getByRole('button', { name: 'Connect assistant' }));
    expect(screen.getByRole('button', { name: 'Connect assistant' })).toBeDisabled();
    await user.click(screen.getByRole('button', { name: /revision 2/ }));
    finish(draftSession(SID, { limit: 4 }, { connection: { state: 'ready' }, requires_new_connection: false }));
    expect(await screen.findByLabelText('Local limit')).toHaveValue(8);
    expect(screen.getByRole('button', { name: 'Connect assistant' })).toBeEnabled();
  });

  it('separates an empty input catalog from a failed catalog load', async () => {
    const user = userEvent.setup();
    authoring.listInputRevisions.mockRejectedValueOnce(
      new ApiError(500, 'INTERNAL', 'raw catalog text'),
    );
    renderPage();
    await openDraft(SID);
    expect(await screen.findByRole('alert')).toHaveTextContent('The request was not accepted.');
    expect(screen.queryByText(/raw catalog text/i)).not.toBeInTheDocument();
    await user.click(screen.getByRole('button', { name: 'Try the input catalog again' }));
    expect(await screen.findByText(/no admitted input revisions/i)).toBeInTheDocument();
    expect(authoring.listInputRevisions.mock.calls[0]?.[1]).toEqual({ limit: 20 });
  });

  it('pages admitted input revisions without sending a null cursor', async () => {
    const user = userEvent.setup();
    const first = inputRevision(`inpfr_${'a'.repeat(32)}`, 'alpha-read');
    const second = inputRevision(`inpfr_${'b'.repeat(32)}`, 'beta-read');
    authoring.listInputRevisions.mockImplementation(
      async (projectId: string, params?: { cursor?: string | null }) => ({
        ok: true as const,
        project_id: projectId,
        revisions: params?.cursor ? [second] : [first],
        next_cursor: params?.cursor ? null : 'page-2',
      }),
    );
    renderPage();
    await openDraft(SID);
    expect(await screen.findByText('alpha-read · revision 1')).toBeInTheDocument();
    await user.click(screen.getByRole('button', { name: 'Next input revisions' }));
    expect(await screen.findByText('beta-read · revision 1')).toBeInTheDocument();
    expect(screen.queryByText('alpha-read · revision 1')).not.toBeInTheDocument();
    expect(authoring.listInputRevisions.mock.calls[0]?.[1]).toEqual({ limit: 20 });
    expect(authoring.listInputRevisions.mock.calls.at(-1)?.[1]).toEqual({
      cursor: 'page-2',
      limit: 20,
    });
  });

  it('reports a plan input revision that the catalog does not list', async () => {
    const sampleA = `smpr_${'1'.repeat(32)}`;
    const missing = `inpfr_${'c'.repeat(32)}`;
    authoring.listSamples.mockResolvedValue({
      ok: true,
      samples: [projectSample(sampleA, 'Sample A')],
    });
    authoring.listInputRevisions.mockImplementation(async (projectId: string) => ({
      ok: true as const,
      project_id: projectId,
      revisions: [inputRevision(`inpfr_${'a'.repeat(32)}`, 'listed-read')],
      next_cursor: null,
    }));
    authoring.getSession.mockImplementation(async (sid: string) => {
      const session = draftSession(sid, { limit: sid === OTHER_SID ? 8 : 4 });
      if (sid === SID && session.draft) {
        session.draft.workflow_samples = [savedPlan(sampleA, missing)];
        session.draft.sample_revision_ids = [sampleA];
      }
      return session;
    });
    renderPage();
    await openDraft(SID);
    expect(await screen.findByText(/no longer listed/i)).toBeInTheDocument();
  });

  it('drops a late input catalog response after the project changes', async () => {
    const user = userEvent.setup();
    const beta = `prj_${'d'.repeat(32)}`;
    let resolveAlpha: (value: ProjectInputRevisionListResponse) => void = () => undefined;
    authoring.listProjects.mockResolvedValue({
      ok: true,
      projects: [
        { project_id: PROJECT, display_name: 'Alpha project' },
        { project_id: beta, display_name: 'Beta project' },
      ],
    });
    authoring.listInputRevisions.mockImplementation((projectId: string) => {
      if (projectId === PROJECT) {
        return new Promise<ProjectInputRevisionListResponse>((resolve) => {
          resolveAlpha = resolve;
        });
      }
      return Promise.resolve({
        ok: true as const,
        project_id: projectId,
        revisions: [inputRevision(`inpfr_${'b'.repeat(32)}`, 'beta-read')],
        next_cursor: null,
      });
    });
    renderPage();
    await openDraft(SID);
    expect(screen.getByText(/loading admitted input revisions/i)).toBeInTheDocument();
    await user.selectOptions(screen.getByRole('combobox', { name: 'Project' }), beta);
    await openDraft(SID);
    expect(await screen.findByText('beta-read · revision 1')).toBeInTheDocument();
    resolveAlpha({
      ok: true,
      project_id: PROJECT,
      revisions: [inputRevision(`inpfr_${'a'.repeat(32)}`, 'alpha-read')],
      next_cursor: null,
    });
    await act(async () => {
      await Promise.resolve();
    });
    expect(screen.queryByText(/alpha-read/)).not.toBeInTheDocument();
    expect(screen.getByText('beta-read · revision 1')).toBeInTheDocument();
  });

  it('keeps a sample-plan edit made while the save request is in flight', async () => {
    const user = userEvent.setup();
    const sampleA = `smpr_${'1'.repeat(32)}`;
    authoring.listSamples.mockResolvedValue({
      ok: true,
      samples: [projectSample(sampleA, 'Sample A')],
    });
    let finish: (value: unknown) => void = () => undefined;
    authoring.saveDraft.mockImplementation(
      (_sid: string, body: DraftWriteBody) =>
        new Promise((resolve) => {
          finish = () => resolve(savedFromBody(SID, body));
        }),
    );
    renderPage();
    await openDraft(SID);
    await user.selectOptions(screen.getByLabelText('Add a sample revision to the plan'), sampleA);
    await user.type(screen.getByLabelText('Sample A target'), 'CTCF');
    await user.click(screen.getByRole('button', { name: 'Save edits' }));
    await user.type(screen.getByLabelText('Sample A target'), 'X');
    finish(undefined);
    expect(await screen.findByText(/you have unsaved edits/i)).toBeInTheDocument();
    expect(screen.getByLabelText('Sample A target')).toHaveValue('CTCFX');
  });

  it('confirms a lost save only when the readback plan matches and the revision advances', async () => {
    const user = userEvent.setup();
    const sampleA = `smpr_${'1'.repeat(32)}`;
    authoring.listSamples.mockResolvedValue({
      ok: true,
      samples: [projectSample(sampleA, 'Sample A')],
    });
    let sent: DraftWriteBody | null = null;
    renderPage();
    await openDraft(SID);
    await user.selectOptions(screen.getByLabelText('Add a sample revision to the plan'), sampleA);
    await user.type(screen.getByLabelText('Sample A target'), 'CTCF');
    authoring.saveDraft.mockImplementation(async (_sid: string, body: DraftWriteBody) => {
      sent = body;
      throw new TypeError('lost');
    });
    authoring.getSession.mockImplementation(async (sid: string) =>
      sent ? savedFromBody(sid, sent, sent.expected_revision + 1) : draftSession(sid, { limit: 4 }),
    );
    await user.click(screen.getByRole('button', { name: 'Save edits' }));
    await waitFor(() => {
      expect(
        screen.queryByText('You have unsaved edits. They are not saved, adopted, or validated.'),
      ).not.toBeInTheDocument();
    });
    expect(screen.getByLabelText('Sample A target')).toHaveValue('CTCF');

    await user.type(screen.getByLabelText('Sample A target'), '2');
    authoring.saveDraft.mockImplementation(async (_sid: string, body: DraftWriteBody) => {
      sent = body;
      throw new TypeError('lost');
    });
    authoring.getSession.mockImplementation(async (sid: string) => {
      const recovered = savedFromBody(
        sid,
        sent ?? bodyFallback(),
        (sent?.expected_revision ?? 1) + 1,
      );
      const plans = structuredClone(recovered.draft?.workflow_samples ?? []);
      const plan = plans[0];
      if (plan && typeof plan === 'object') {
        (plan as { target?: string }).target = 'OTHER';
      }
      if (recovered.draft) recovered.draft.workflow_samples = plans;
      return recovered;
    });
    await user.click(screen.getByRole('button', { name: 'Save edits' }));
    expect(await screen.findByText(/nothing is overwritten/i)).toBeInTheDocument();
    expect(screen.getByLabelText('Sample A target')).toHaveValue('CTCF2');
  });

  it('does not keep a validation snapshot current after a sample-plan edit', async () => {
    const user = userEvent.setup();
    const sampleA = `smpr_${'1'.repeat(32)}`;
    const snapshotId = `vsnap_${'a'.repeat(32)}`;
    authoring.listSamples.mockResolvedValue({
      ok: true,
      samples: [projectSample(sampleA, 'Sample A')],
    });
    authoring.validate.mockResolvedValueOnce({
      draft_revision: 1,
      ok: true,
      snapshot: {
        snapshot_id: snapshotId,
        expires_at: '2026-11-17T00:00:00Z',
      },
    });
    renderPage();
    await openDraft(SID);
    await user.click(screen.getByRole('button', { name: 'Validate draft' }));
    expect(await screen.findByText(snapshotId)).toBeInTheDocument();
    await user.selectOptions(screen.getByLabelText('Add a sample revision to the plan'), sampleA);
    expect(await screen.findByText(/not for the current draft/i)).toBeInTheDocument();
    expect(screen.queryByText(snapshotId)).not.toBeInTheDocument();
  });

  it.each(['acknowledged', 'lost-response'] as const)(
    'becomes clean after a PE plan is saved as SE and %s',
    async (mode) => {
      const user = userEvent.setup();
      const sampleA = `smpr_${'1'.repeat(32)}`;
      const input1 = `inpfr_${'2'.repeat(32)}`;
      const input2 = `inpfr_${'3'.repeat(32)}`;
      authoring.listSamples.mockResolvedValue({
        ok: true,
        samples: [projectSample(sampleA, 'Sample A')],
      });
      authoring.listInputRevisions.mockResolvedValue({
        ok: true,
        project_id: PROJECT,
        revisions: [
          inputRevision(input1, 'read-one'),
          inputRevision(input2, 'read-two'),
        ],
        next_cursor: null,
      });
      const initial = draftSession(SID, { limit: 4 });
      initial.draft!.sample_revision_ids = [sampleA];
      initial.draft!.workflow_samples = [
        {
          ...savedPlan(sampleA, input1),
          layout: 'PE',
          reads: [
            { read: 1, input_file_revision_id: input1 },
            { read: 2, input_file_revision_id: input2 },
          ],
        },
      ];
      let saved: ReturnType<typeof savedFromBody> | null = null;
      authoring.getSession.mockImplementation(async () => saved ?? initial);
      authoring.saveDraft.mockImplementation(async (sid: string, body: DraftWriteBody) => {
        saved = savedFromBody(sid, body);
        if (mode === 'lost-response') throw new TypeError('response lost after server commit');
        return saved;
      });
      renderPage();
      await openDraft(SID);
      expect(await screen.findByLabelText('Sample A layout')).toHaveValue('PE');
      await user.selectOptions(screen.getByLabelText('Sample A layout'), 'SE');
      await user.click(screen.getByRole('button', { name: 'Save edits' }));
      await waitFor(() => expect(authoring.saveDraft).toHaveBeenCalledTimes(1));
      expect(authoring.saveDraft.mock.calls[0]?.[1].workflow_samples[0]).toMatchObject({
        layout: 'SE',
        reads: [{ read: 1, input_file_revision_id: input1 }],
      });
      expect(authoring.saveDraft.mock.calls[0]?.[1].workflow_samples[0].reads).toHaveLength(1);
      await waitFor(() => {
        expect(screen.getByRole('button', { name: 'Validate draft' })).toBeEnabled();
        expect(
          screen.queryByText('You have unsaved edits. They are not saved, adopted, or validated.'),
        ).not.toBeInTheDocument();
      });
      expect(screen.queryByLabelText('Sample A read 2')).not.toBeInTheDocument();
    },
  );

  it('keeps an edit made while a paired plan is being saved as single-end', async () => {
    const user = userEvent.setup();
    const sampleA = `smpr_${'1'.repeat(32)}`;
    const input1 = `inpfr_${'2'.repeat(32)}`;
    const input2 = `inpfr_${'3'.repeat(32)}`;
    authoring.listSamples.mockResolvedValue({
      ok: true,
      samples: [projectSample(sampleA, 'Sample A')],
    });
    authoring.listInputRevisions.mockResolvedValue({
      ok: true,
      project_id: PROJECT,
      revisions: [
        inputRevision(input1, 'read-one'),
        inputRevision(input2, 'read-two'),
      ],
      next_cursor: null,
    });
    const initial = draftSession(SID, { limit: 4 });
    initial.draft!.sample_revision_ids = [sampleA];
    initial.draft!.workflow_samples = [
      {
        ...savedPlan(sampleA, input1),
        layout: 'PE',
        reads: [
          { read: 1, input_file_revision_id: input1 },
          { read: 2, input_file_revision_id: input2 },
        ],
      },
    ];
    authoring.getSession.mockResolvedValue(initial);
    let finish: (value: unknown) => void = () => undefined;
    authoring.saveDraft.mockImplementation(
      (_sid: string, body: DraftWriteBody) =>
        new Promise((resolve) => {
          finish = () => resolve(savedFromBody(SID, body));
        }),
    );
    renderPage();
    await openDraft(SID);
    await user.selectOptions(await screen.findByLabelText('Sample A layout'), 'SE');
    await user.click(screen.getByRole('button', { name: 'Save edits' }));
    await user.type(screen.getByLabelText('Sample A target'), 'X');
    finish(undefined);
    expect(await screen.findByText(/you have unsaved edits/i)).toBeInTheDocument();
    expect(screen.getByLabelText('Sample A target')).toHaveValue('CTCFX');
    expect(screen.getByRole('button', { name: 'Validate draft' })).toBeDisabled();
    expect(authoring.saveDraft.mock.calls[0]?.[1].workflow_samples[0].target).toBe('CTCF');
  });

  it('uses the sample plan as the only editable sample selection', async () => {
    const user = userEvent.setup();
    const sampleA = `smpr_${'1'.repeat(32)}`;
    const sampleB = `smpr_${'4'.repeat(32)}`;
    const input1 = `inpfr_${'2'.repeat(32)}`;
    authoring.listSamples.mockResolvedValue({
      ok: true,
      samples: [
        projectSample(sampleA, 'Sample A'),
        projectSample(sampleB, 'Sample B'),
      ],
    });
    authoring.listInputRevisions.mockResolvedValue({
      ok: true,
      project_id: PROJECT,
      revisions: [inputRevision(input1, 'read-one')],
      next_cursor: null,
    });
    const initial = draftSession(SID, { limit: 4 });
    initial.draft!.sample_revision_ids = [sampleA, sampleB];
    initial.draft!.workflow_samples = [
      savedPlan(sampleA, input1),
      { ...savedPlan(sampleB, input1), target: 'H3K27ac' },
    ];
    authoring.getSession.mockResolvedValue(initial);
    authoring.saveDraft.mockImplementation(async (sid: string, body: DraftWriteBody) =>
      savedFromBody(sid, body),
    );
    renderPage();
    await openDraft(SID);
    const checkboxA = await screen.findByRole('checkbox', { name: 'Sample A' });
    const checkboxB = screen.getByRole('checkbox', { name: 'Sample B' });
    expect(checkboxA).toBeDisabled();
    expect(checkboxA).toBeChecked();
    expect(checkboxB).toBeDisabled();
    expect(checkboxB).toBeChecked();
    expect(screen.getByText(/these checks follow the workflow sample plan/i)).toBeInTheDocument();

    await user.click(screen.getByRole('button', { name: 'Remove sample plan 1' }));
    expect(screen.getByRole('checkbox', { name: 'Sample A' })).toBeDisabled();
    expect(screen.getByRole('checkbox', { name: 'Sample A' })).not.toBeChecked();
    expect(screen.getByRole('checkbox', { name: 'Sample B' })).toBeChecked();
    await editLimit(user, '5');
    await user.click(screen.getByRole('button', { name: 'Save edits' }));
    await waitFor(() => expect(authoring.saveDraft).toHaveBeenCalledTimes(1));
    expect(authoring.saveDraft.mock.calls[0]?.[1].sample_revision_ids).toEqual([sampleB]);
    expect(authoring.saveDraft.mock.calls[0]?.[1].workflow_samples).toHaveLength(1);
    expect(authoring.saveDraft.mock.calls[0]?.[1].workflow_samples[0].sample_revision_id).toBe(
      sampleB,
    );

    await user.click(screen.getByRole('button', { name: 'Remove sample plan 1' }));
    expect(screen.getByRole('checkbox', { name: 'Sample B' })).toBeEnabled();
    expect(screen.getByRole('checkbox', { name: 'Sample B' })).not.toBeChecked();
    expect(screen.queryByText(/these checks follow the workflow sample plan/i)).not.toBeInTheDocument();
    await user.click(screen.getByRole('button', { name: 'Save edits' }));
    await waitFor(() => expect(authoring.saveDraft).toHaveBeenCalledTimes(2));
    expect(authoring.saveDraft.mock.calls[1]?.[1].sample_revision_ids).toEqual([]);
    expect(authoring.saveDraft.mock.calls[1]?.[1].workflow_samples).toEqual([]);
  });

  it('restores the saved plan when a removed row is discarded', async () => {
    const user = userEvent.setup();
    const sampleA = `smpr_${'1'.repeat(32)}`;
    const input1 = `inpfr_${'2'.repeat(32)}`;
    authoring.listSamples.mockResolvedValue({
      ok: true,
      samples: [projectSample(sampleA, 'Sample A')],
    });
    authoring.listInputRevisions.mockResolvedValue({
      ok: true,
      project_id: PROJECT,
      revisions: [inputRevision(input1, 'read-one')],
      next_cursor: null,
    });
    const initial = draftSession(SID, { limit: 4 });
    initial.draft!.sample_revision_ids = [sampleA];
    initial.draft!.workflow_samples = [savedPlan(sampleA, input1)];
    authoring.getSession.mockResolvedValue(initial);
    renderPage();
    await openDraft(SID);
    await user.click(await screen.findByRole('button', { name: 'Remove sample plan 1' }));
    expect(screen.getByRole('checkbox', { name: 'Sample A' })).not.toBeChecked();
    await user.click(screen.getByRole('button', { name: 'Discard edits' }));
    expect(screen.getByRole('checkbox', { name: 'Sample A' })).toBeChecked();
    expect(screen.getByRole('checkbox', { name: 'Sample A' })).toBeDisabled();
    expect(screen.getByLabelText('Sample A layout')).toHaveValue('SE');
    expect(authoring.saveDraft).not.toHaveBeenCalled();
  });
});

function renderPage() {
  return renderWithRouter(
    [
      {
        path: '/workflows/:workflowId/configuration-drafts',
        element: <DraftRoute />,
      },
    ],
    { initialEntries: [`/workflows/${WORKFLOW_ID}/configuration-drafts`] },
  );
}

function DraftRoute() {
  const params = useParams();
  return <ConfigurationDraftsPage workflowId={params.workflowId ?? ''} />;
}

async function openDraft(sid: string) {
  const user = userEvent.setup();
  const revision = sid === OTHER_SID ? 2 : 1;
  await user.click(await screen.findByRole('button', { name: new RegExp(`revision ${revision}`) }));
  await screen.findByLabelText('Local limit');
}

async function editLimit(user: ReturnType<typeof userEvent.setup>, value: string) {
  const limit = await screen.findByLabelText('Local limit');
  await user.clear(limit);
  await user.type(limit, value);
  expect(
    await screen.findByText(
      'You have unsaved edits. They are not saved, adopted, or validated.',
    ),
  ).toBeInTheDocument();
}

async function connectReady() {
  const user = userEvent.setup();
  authoring.openConnection.mockImplementation(async (sid: string) => ({
    ...(await authoring.getSession(sid)),
    connection: { state: 'ready' },
    requires_new_connection: false,
  }));
  await user.click(screen.getByRole('button', { name: 'Connect assistant' }));
  expect(await screen.findByText('Assistant available')).toBeInTheDocument();
}

function projectSample(sampleRevisionId: string, displayName: string) {
  return {
    sample_id: `smp_${sampleRevisionId.slice(-32)}`,
    sample_revision_id: sampleRevisionId,
    display_name: displayName,
  };
}

function inputRevision(inputFileRevisionId: string, stableKey: string) {
  return {
    input_file_id: `inpf_${inputFileRevisionId.slice(-32)}`,
    stable_key: stableKey,
    input_file_revision_id: inputFileRevisionId,
    revision_number: 1,
    size_bytes: 4,
    content_sha256: 'ab'.repeat(32),
  };
}

function savedPlan(sampleRevisionId: string, inputFileRevisionId: string, target = 'CTCF') {
  return {
    sample_revision_id: sampleRevisionId,
    assay: 'chipseq',
    target,
    peak_mode: 'narrow',
    layout: 'SE',
    role: 'treatment',
    control_sample_revision_id: null,
    reads: [{ read: 1, input_file_revision_id: inputFileRevisionId }],
  };
}

interface DraftWriteBody {
  expected_revision: number;
  config: { limit: number };
  options: AuthoringDraftDocument['options'];
  sample_revision_ids?: string[];
  workflow_samples?: AuthoringDraftDocument['workflow_samples'];
  reference_profile_revision_id?: string | null;
}

function bodyFallback(): DraftWriteBody {
  return { expected_revision: 1, config: { limit: 4 }, options: {} };
}

function savedFromBody(sid: string, body: DraftWriteBody, revision = body.expected_revision + 1) {
  const saved = draftSession(sid, body.config, { draft_revision: revision });
  if (!saved.draft) return saved;
  saved.draft.options = body.options;
  saved.draft.sample_revision_ids = [...(body.sample_revision_ids ?? [])];
  saved.draft.workflow_samples = body.workflow_samples ?? [];
  saved.draft.reference_profile_revision_id = body.reference_profile_revision_id ?? null;
  return saved;
}

function referenceProfile(revisionId: string, displayName: string) {
  return {
    profile_id: `refp_${revisionId.slice(-32)}`,
    revision_id: revisionId,
    revision_number: 1,
    display_name: displayName,
    organism: 'synthetic',
    assembly: 'test',
    identity_sha256: 'ab'.repeat(32),
  };
}

function summary(sid: string, revision = 1) {
  return {
    sid,
    project_id: PROJECT,
    workflow_id: WORKFLOW_ID,
    draft_state: 'active' as const,
    draft_revision: revision,
    expires_at: '2026-11-17T00:00:00Z',
    purge_after: '2026-11-24T00:00:00Z',
    connection: { state: 'closed' as const },
    requires_new_connection: true,
  };
}

function draftSession(
  sid: string,
  config: { limit: number },
  overrides: Partial<AuthoringSessionResponse> = {},
): AuthoringSessionResponse {
  const other = sid === OTHER_SID;
  return {
    ok: true,
    sid,
    project_id: PROJECT,
    workflow_id: WORKFLOW_ID,
    draft_state: 'active',
    draft_revision: other ? 2 : 1,
    expires_at: '2026-11-17T00:00:00Z',
    purge_after: '2026-11-24T00:00:00Z',
    schema_digest: 'a'.repeat(64),
    projection_digest: other ? 'c'.repeat(64) : 'b'.repeat(64),
    draft: {
      config,
      options: {},
      samples: SECRET_PATH,
      sample_revision_ids: [],
      input_selections: [],
      reference_profile_revision_id: null,
    },
    authoring_capability: {
      available: true,
      projection_version: 'hw-a1/1',
      allowed_intents: ['suggest', 'explain_issues'],
      allowed_issue_codes: [
        { code: 'SAMPLE_SELECTION_REQUIRED', label: 'Select a sample revision.' },
      ],
      fields: [
        {
          token: other ? 'resource.other' : 'resource.limit',
          label: other ? 'Other limit' : 'Example limit',
          type: 'integer',
          constraints: { type: 'integer', minimum: 0, maximum: 8 },
        },
      ],
    },
    connection: { state: 'closed' },
    requires_new_connection: true,
    ...overrides,
  };
}

function receiptEntry(turnId: string, after = 2) {
  return {
    turn_id: turnId,
    adoption_receipt: {
      proposal_id: PROPOSAL,
      base_revision: 1,
      result_revision: after,
      changed: true,
      adopted_at: '2026-11-10T00:00:00Z',
      draft_expires_at: '2026-11-17T00:00:00Z',
    },
  };
}

function adoptedTurn(after = 2, turnId = TURN): AuthoringTurnResponse {
  return {
    ...proposalTurn(after),
    turn_id: turnId,
    proposal_state: 'adopted',
    adoptable: false,
  };
}

function proposalTurn(after = 2): AuthoringTurnResponse {
  return {
    ok: true,
    turn_id: TURN,
    client_turn_id: 'client',
    status: 'completed',
    result_kind: 'proposal',
    proposal_id: PROPOSAL,
    proposal_digest: DIGEST,
    adoptable: true,
    proposal_state: 'pending',
    proposal: {
      changes: [
        {
          field_token: 'resource.limit',
          value: after,
          before: { present: true, token: 'resource.limit', value: 4 },
          after: { present: true, token: 'resource.limit', value: after },
        },
      ],
      reason_codes: [],
    },
  };
}

function explanationTurn(): AuthoringTurnResponse {
  return {
    ok: true,
    turn_id: TURN,
    client_turn_id: 'client',
    status: 'completed',
    result_kind: 'explanation',
    adoptable: false,
    explanation: { reason_codes: ['SAMPLE_SELECTION_REQUIRED'] },
  };
}
